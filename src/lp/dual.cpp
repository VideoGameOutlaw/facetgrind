// Dual simplex: steepest edge pricing, Harris ratio test with bound flipping, cost perturbation.
#include <algorithm>
#include <cmath>

#include "lp/simplex.hpp"

namespace fg {

Status Simplex::dual(const SimplexOptions& o) {
  bool perturbing = o.perturb;
  for (int round = 0; round < 12; ++round) {
    if (!factored_ || lu_.updates() > 0) refactor();
    for (int j = 0; j < N_; ++j) placeNonbasic(j);
    if (!costsChanged_ && perturbing && round < 3) perturbCosts();
    computeDuals();
    makeDualFeasible(o.dualTol);
    computeDuals();
    computePrimals();
    Status s = dualLoop(o);
    if (s == Status::IterLimit) return s;
    if (s == Status::Failed) {
      slackBasis();
      restoreCosts();
      continue;
    }
    if (s == Status::Cutoff) {
      // The bound was reached with modified costs: check it with the true ones.
      restoreCosts();
      computeDuals();
      if (dualFeasible(o.dualTol)) return s;
      perturbing = false;
      continue;
    }
    if (s == Status::Infeasible) {
      restoreCosts();
      computeDuals();
      return s;
    }
    bool changed = costsChanged_;
    restoreCosts();
    if (lu_.updates() > 0) refactor();
    computePrimals();
    computeDuals();
    if (sumInfeasibility(10 * o.primalTol) > 0 && round < 8) continue;
    if (!changed && dualFeasible(o.dualTol)) return Status::Optimal;
    if (dualFeasible(o.dualTol) && sumInfeasibility(o.primalTol) == 0) return Status::Optimal;
    return primal(o);
  }
  return primal(o);
}

Status Simplex::dualLoop(const SimplexOptions& o) {
  if (!dseValid_) {
    dse_.assign(m_, 1.0);
    dseValid_ = true;
  }
  std::vector<double> alpha(N_, 0.0);
  std::vector<int> nz;
  struct Cand {
    int j;
    double a;  // sign-adjusted
  };
  std::vector<Cand> cand, rest, group, best;
  std::vector<int> flips;
  long sinceCheck = 0;
  const long cap = iter_ + 20000 + 100L * (n_ + m_);  // only reached when something is badly wrong
  int failures = 0;

  for (;;) {
    if (iter_ >= o.maxIter) return Status::IterLimit;
    if (iter_ >= cap) return Status::Failed;
    if (lu_.updates() > 0 && lu_.wantsRefactor()) {
      refactor();
      computePrimals();
      computeDuals();
      // Rounding may have pushed some reduced costs across zero.
      for (int j = 0; j < N_; ++j) {
        if (at_[j] == At::Basic || lo_[j] == hi_[j]) continue;
        if ((at_[j] != At::Upper && dj_[j] < -o.dualTol) || (at_[j] != At::Lower && dj_[j] > o.dualTol)) {
          bool boxed = lo_[j] > -kInf && hi_[j] < kInf;
          if (boxed && std::fabs(dj_[j]) > 1e-5) {
            at_[j] = at_[j] == At::Lower ? At::Upper : At::Lower;
            placeNonbasic(j);
          } else {
            cost_[j] -= dj_[j];
            dj_[j] = 0;
            costsChanged_ = true;
          }
        }
      }
      computePrimals();
    }
    if (o.cutoff < kInf && ++sinceCheck >= 10) {
      sinceCheck = 0;
      double v = d_->offset;
      for (int j = 0; j < N_; ++j) v += cost_[j] * x_[j];
      if (v > o.cutoff) return Status::Cutoff;
    }
    // Leaving row.
    int r = -1;
    double bestMerit = 0;
    for (int s = 0; s < m_; ++s) {
      double inf = infeasibility(head_[s], o.primalTol);
      if (inf > 0 && inf * inf > bestMerit * dse_[s]) {
        bestMerit = inf * inf / dse_[s];
        r = s;
      }
    }
    if (r < 0) return Status::Optimal;
    int leave = head_[r];
    bool below = x_[leave] < lo_[leave];
    double target = below ? lo_[leave] : hi_[leave];
    double sgn = below ? -1 : 1;

    rho_.clear();
    rho_.a[r] = 1;
    rho_.idx.push_back(r);
    lu_.btran(rho_);
    priceRow(rho_, alpha, nz);

    cand.clear();
    for (int j : nz) {
      if (lo_[j] == hi_[j]) continue;
      double a = sgn * alpha[j];
      if (std::fabs(a) < 1e-9) continue;
      if (at_[j] == At::Free || (at_[j] == At::Lower && a > 0) || (at_[j] == At::Upper && a < 0)) cand.push_back({j, a});
    }
    if (cand.empty()) {
      farkas_.assign(m_, 0.0);
      // y = -sgn * rho makes sup (y'Ax - y'r) negative.
      rho_.forEach([&](int i, double v) { farkas_[i] = v; });
      if (farkasOk(farkas_)) return Status::Infeasible;
      for (double& v : farkas_) v = -v;
      if (farkasOk(farkas_)) return Status::Infeasible;
      if (lu_.updates() > 0) {
        refactor();
        computePrimals();
        computeDuals();
        continue;
      }
      // Too close to call for this row: a primal phase 1 decides.
      return primalLoop(o) == Status::Infeasible ? Status::Infeasible : Status::Optimal;
    }
    // Bound flipping ratio test with Harris tolerance.
    double slope = std::fabs(x_[leave] - target);
    flips.clear();
    best.clear();
    rest = cand;
    size_t flipCount = 0;
    std::vector<std::vector<Cand>> groups;
    while (!rest.empty()) {
      double tmax = kInf;
      for (auto& c : rest) {
        double slack = at_[c.j] == At::Free ? 0 : std::max(0.0, dj_[c.j] * (c.a > 0 ? 1 : -1));
        tmax = std::min(tmax, (slack + o.dualTol) / std::fabs(c.a));
      }
      group.clear();
      size_t w = 0;
      double drop = 0;
      for (auto& c : rest) {
        double slack = at_[c.j] == At::Free ? 0 : std::max(0.0, dj_[c.j] * (c.a > 0 ? 1 : -1));
        if (slack / std::fabs(c.a) <= tmax) {
          group.push_back(c);
          double range = hi_[c.j] < kInf && lo_[c.j] > -kInf ? hi_[c.j] - lo_[c.j] : kInf;
          drop = range >= kInf ? kInf : drop + std::fabs(c.a) * range;
        } else {
          rest[w++] = c;
        }
      }
      rest.resize(w);
      groups.push_back(group);
      if (drop >= kInf || slope - drop < 0) break;
      slope -= drop;
    }
    // Last group with an acceptable pivot; earlier groups are flipped.
    int q = -1;
    double aq = 0;
    double global = 0;
    for (auto& g : groups)
      for (auto& c : g) global = std::max(global, std::fabs(c.a));
    for (size_t g = groups.size(); g-- > 0;) {
      double mx = 0;
      for (auto& c : groups[g])
        if (std::fabs(c.a) > std::fabs(mx) || (std::fabs(c.a) == std::fabs(mx) && c.j < q)) {
          mx = c.a;
          q = c.j;
        }
      aq = mx;
      flipCount = g;
      if (std::fabs(mx) >= 1e-3 * std::min(1.0, global) || g == 0) break;
    }
    if (std::fabs(aq) < 1e-7 && lu_.updates() > 0) {
      refactor();
      computePrimals();
      computeDuals();
      if (++failures > 20) return Status::Failed;
      continue;
    }

    // Entering column and numerical check of the pivot.
    loadColumn(q, col_);
    lu_.ftran(col_, true);
    double pivot = col_.a[r];
    if (std::fabs(pivot - sgn * aq) > 1e-7 * (1 + std::fabs(pivot)) || std::fabs(pivot) < 1e-9) {
      if (lu_.updates() > 0) {
        refactor();
        computePrimals();
        computeDuals();
        if (++failures > 50) return Status::Failed;
        continue;
      }
      if (std::fabs(pivot) < 1e-9) return Status::Failed;
    }
    double theta = dj_[q] / aq;
    if (theta < 0) theta = 0;
    // Dual update in the sign-adjusted direction.
    for (int j : nz) {
      double step = theta * sgn * alpha[j];
      if (step != 0) dj_[j] -= step;
    }
    double exactQ = dj_[q];
    if (exactQ != 0) {  // Harris let d_q be slightly wrong: absorb it in the cost
      cost_[q] -= exactQ;
      costsChanged_ = true;
    }
    dj_[q] = 0;
    dj_[leave] = -theta * sgn;
    // Flip passed variables.
    flip_.clear();
    bool any = false;
    for (size_t g = 0; g < flipCount; ++g)
      for (auto& c : groups[g]) {
        int j = c.j;
        double before = x_[j];
        at_[j] = at_[j] == At::Lower ? At::Upper : At::Lower;
        x_[j] = at_[j] == At::Lower ? lo_[j] : hi_[j];
        double delta = x_[j] - before;
        if (delta == 0) continue;
        any = true;
        if (j >= n_) {
          if (flip_.a[j - n_] == 0) flip_.idx.push_back(j - n_);
          flip_.a[j - n_] -= delta;
        } else {
          for (int k = d_->start[j]; k < d_->start[j + 1]; ++k) {
            if (flip_.a[d_->index[k]] == 0) flip_.idx.push_back(d_->index[k]);
            flip_.a[d_->index[k]] += delta * d_->value[k];
          }
        }
      }
    if (any) {
      std::sort(flip_.idx.begin(), flip_.idx.end());
      flip_.idx.erase(std::unique(flip_.idx.begin(), flip_.idx.end()), flip_.idx.end());
      lu_.ftran(flip_);
      flip_.forEach([&](int s, double v) { x_[head_[s]] -= v; });
    }
    // Any other reduced cost left on the wrong side is shifted.
    for (auto& g : groups)
      for (auto& c : g) {
        int j = c.j;
        if (j == q) continue;
        if ((at_[j] == At::Lower && dj_[j] < 0) || (at_[j] == At::Upper && dj_[j] > 0) ||
            (at_[j] == At::Free && dj_[j] != 0)) {
          cost_[j] -= dj_[j];
          dj_[j] = 0;
          costsChanged_ = true;
        }
      }
    // Primal step.
    double tp = (x_[leave] - target) / pivot;
    col_.forEach([&](int s, double v) { x_[head_[s]] -= tp * v; });
    x_[q] += tp;
    x_[leave] = target;
    // Steepest edge update.
    double wr = 0;
    rho_.forEach([&](int, double v) { wr += v * v; });
    tau_.clear();
    rho_.forEach([&](int i, double v) {
      tau_.a[i] = v;
      tau_.idx.push_back(i);
    });
    if (!rho_.sparse) tau_.sparse = false;
    lu_.ftran(tau_);
    double newWr = wr / (pivot * pivot);
    col_.forEach([&](int s, double v) {
      if (s == r) return;
      double k = v / pivot;
      double w = dse_[s] + k * (k * wr - 2 * tau_.a[s]);
      dse_[s] = std::max(w, 1e-4);
    });
    dse_[r] = std::max(newWr, 1e-4);

    at_[leave] = below ? At::Lower : At::Upper;
    slotOf_[leave] = -1;
    at_[q] = At::Basic;
    head_[r] = q;
    slotOf_[q] = r;
    ++iter_;
    if (!lu_.update(r, pivot)) {
      refactor();
      computePrimals();
      computeDuals();
    }
  }
}

}  // namespace fg
