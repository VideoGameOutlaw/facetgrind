// Primal simplex: composite phase 1 with a piecewise linear ratio test, devex pricing, Harris
// ratio test in phase 2, bound perturbation against stalling, and Bland's rule on request.
#include <algorithm>
#include <cmath>

#include "lp/simplex.hpp"

namespace fg {

Status Simplex::primal(const SimplexOptions& o) {
  SimplexOptions p = o;
  for (int round = 0; round < 12; ++round) {
    if (round >= 9) p.bland = true;
    if (!factored_ || lu_.updates() > 0) refactor();
    for (int j = 0; j < N_; ++j) placeNonbasic(j);
    computePrimals();
    Status s = primalLoop(p);
    if (s == Status::IterLimit) return s;
    if (s == Status::Failed) {
      restoreBounds();
      slackBasis();
      continue;
    }
    bool wasPerturbed = boundsChanged_;
    if (boundsChanged_) {
      restoreBounds();
      if (lu_.updates() > 0) refactor();
      computePrimals();
    }
    if (s == Status::Infeasible) {
      if (!wasPerturbed) return s;
      if (farkasOk(farkas_)) return s;
      continue;
    }
    if (s == Status::Unbounded) {
      if (sumInfeasibility(o.primalTol) == 0) return s;
      continue;
    }
    computeDuals();
    if (sumInfeasibility(o.primalTol) == 0) {
      if (dualFeasible(o.dualTol)) return s;
      continue;
    }
    // Undoing the perturbation cost primal feasibility; the basis is dual feasible.
    if (dualFeasible(o.dualTol) && round < 6) {
      Status t = dualLoop(p);
      if (t == Status::Infeasible || t == Status::IterLimit) return t;
      if (t == Status::Failed) {
        slackBasis();
        continue;
      }
      restoreCosts();
      refactor();
      computePrimals();
      computeDuals();
      if (sumInfeasibility(o.primalTol) == 0 && dualFeasible(o.dualTol)) return Status::Optimal;
    }
  }
  return Status::Failed;
}

int Simplex::choosePrimal(const SimplexOptions& o, bool phase1, const std::vector<double>& d) {
  int q = -1;
  double best = 0;
  double tol = phase1 ? 1e-9 : o.dualTol;
  for (int j = 0; j < N_; ++j) {
    if (at_[j] == At::Basic || lo_[j] == hi_[j]) continue;
    double v = d[j];
    bool ok = (at_[j] != At::Upper && v < -tol) || (at_[j] != At::Lower && v > tol);
    if (!ok) continue;
    if (o.bland) return j;
    double merit = v * v / devex_[j];
    if (at_[j] == At::Free) merit *= 1e6;
    if (merit > best) {
      best = merit;
      q = j;
    }
  }
  return q;
}

Status Simplex::primalLoop(const SimplexOptions& o) {
  devex_.assign(N_, 1.0);
  std::vector<double> d1(N_, 0.0), alpha(N_, 0.0);
  std::vector<int> nz;
  struct Break {
    double t;
    int s;
    double slope;
    bool toUpper;
  };
  std::vector<Break> breaks;
  bool duals = false;
  int failures = 0;
  long stall = 0;
  const long cap = iter_ + 20000 + 100L * (n_ + m_);
  double lastObj = kInf, lastInf = kInf;
  std::vector<double> y(m_);

  for (;;) {
    if (iter_ >= o.maxIter) return Status::IterLimit;
    if (iter_ >= cap && !o.bland) return Status::Failed;
    if (lu_.updates() > 0 && lu_.wantsRefactor()) {
      refactor();
      computePrimals();
      duals = false;
    }
    double inf = sumInfeasibility(o.primalTol);
    bool phase1 = inf > 0;
    if (phase1) {
      work_.clear();
      work_.sparse = false;
      for (int s = 0; s < m_; ++s) {
        int j = head_[s];
        work_.a[s] = x_[j] < lo_[j] - o.primalTol ? -1 : x_[j] > hi_[j] + o.primalTol ? 1 : 0;
      }
      lu_.btran(work_);
      y = work_.a;
      for (int j = 0; j < n_; ++j) {
        double v = 0;
        if (at_[j] != At::Basic)
          for (int k = d_->start[j]; k < d_->start[j + 1]; ++k) v -= y[d_->index[k]] * d_->value[k];
        d1[j] = v;
      }
      for (int i = 0; i < m_; ++i) d1[n_ + i] = at_[n_ + i] == At::Basic ? 0 : y[i];
      duals = false;
    } else if (!duals) {
      computeDuals();
      duals = true;
    }
    const std::vector<double>& d = phase1 ? d1 : dj_;
    // Watch for stalling.
    double obj = 0;
    if (phase1) {
      stall = inf < lastInf * (1 - 1e-9) ? 0 : stall + 1;
      lastInf = std::min(lastInf, inf);
      lastObj = kInf;
    } else {
      for (int j = 0; j < N_; ++j) obj += cost_[j] * x_[j];
      stall = obj < lastObj - 1e-9 * (1 + std::fabs(obj)) ? 0 : stall + 1;
      lastObj = std::min(lastObj, obj);
      lastInf = kInf;
    }
    if (!o.bland && o.perturb && !boundsChanged_ && stall > 60 + m_ / 10) {
      perturbBounds();
      computePrimals();
      duals = false;
      stall = 0;
      lastObj = lastInf = kInf;
      continue;
    }
    if (stall > 5000 + 20L * m_ && !o.bland) return Status::Failed;

    int q = choosePrimal(o, phase1, d);
    if (q < 0) {
      if (lu_.updates() > 0) {
        refactor();
        computePrimals();
        duals = false;
        continue;
      }
      if (!phase1) return Status::Optimal;
      farkas_ = y;
      if (farkasOk(farkas_)) return Status::Infeasible;
      for (double& v : farkas_) v = -v;
      if (farkasOk(farkas_)) return Status::Infeasible;
      if (boundsChanged_) return Status::Infeasible;  // primal() restores and retries
      if (inf < 1e-5) {
        // Infeasible by a hair: report it as feasible only if nothing better can be shown.
        return inf < 1e-6 ? Status::Optimal : Status::Infeasible;
      }
      return Status::Infeasible;
    }
    double dir = d[q] < 0 ? 1 : -1;
    loadColumn(q, col_);
    lu_.ftran(col_, true);

    double range = lo_[q] > -kInf && hi_[q] < kInf ? hi_[q] - lo_[q] : kInf;
    int r = -1;
    bool toUpper = false;
    double step = kInf;
    if (phase1) {
      breaks.clear();
      col_.forEach([&](int s, double v) {
        if (std::fabs(v) < 1e-9) return;
        int j = head_[s];
        double rate = -dir * v;  // change of x_j per unit step
        double xj = x_[j];
        double mag = std::fabs(rate);
        bool lowInf = xj < lo_[j] - o.primalTol, highInf = xj > hi_[j] + o.primalTol;
        if (rate > 0) {
          if (lowInf) breaks.push_back({(lo_[j] - xj) / mag, s, mag, false});
          if (!highInf && hi_[j] < kInf) breaks.push_back({std::max(0.0, hi_[j] - xj) / mag, s, mag, true});
        } else {
          if (highInf) breaks.push_back({(xj - hi_[j]) / mag, s, mag, true});
          if (!lowInf && lo_[j] > -kInf) breaks.push_back({std::max(0.0, xj - lo_[j]) / mag, s, mag, false});
        }
      });
      std::sort(breaks.begin(), breaks.end(), [](const Break& a, const Break& b) {
        return a.t != b.t ? a.t < b.t : a.s < b.s;
      });
      double slope = std::fabs(d[q]);
      size_t k = 0, last = 0;
      for (; k < breaks.size(); ++k) {
        slope -= breaks[k].slope;
        last = k;
        if (slope <= 0) break;
      }
      if (!breaks.empty() && slope <= 1e-9 * (1 + std::fabs(d[q]))) {
        // Among breakpoints not beyond the last one prefer a large pivot.
        size_t pick = last;
        for (size_t t = last; t-- > 0;) {
          if (breaks[t].t < breaks[last].t - 1e-7) break;
          if (breaks[t].slope > breaks[pick].slope) pick = t;
        }
        double mx = 0;
        for (size_t t = 0; t <= last; ++t) mx = std::max(mx, breaks[t].slope);
        while (pick > 0 && breaks[pick].slope < 1e-5 * mx) --pick;
        r = breaks[pick].s;
        step = breaks[pick].t;
        toUpper = breaks[pick].toUpper;
      } else if (!breaks.empty()) {
        size_t pick = breaks.size() - 1;
        r = breaks[pick].s;
        step = breaks[pick].t;
        toUpper = breaks[pick].toUpper;
      }
    } else {
      double tol = o.bland ? 0 : o.primalTol * 0.5;
      double tmax = kInf;
      col_.forEach([&](int s, double v) {
        if (std::fabs(v) < 1e-9) return;
        int j = head_[s];
        double rate = -dir * v;
        if (rate > 0 && hi_[j] < kInf) tmax = std::min(tmax, (std::max(0.0, hi_[j] - x_[j]) + tol) / rate);
        if (rate < 0 && lo_[j] > -kInf) tmax = std::min(tmax, (std::max(0.0, x_[j] - lo_[j]) + tol) / -rate);
      });
      double bestPivot = 0;
      if (tmax < kInf)
        col_.forEach([&](int s, double v) {
          if (std::fabs(v) < 1e-9) return;
          int j = head_[s];
          double rate = -dir * v;
          double room;
          bool up;
          if (rate > 0 && hi_[j] < kInf) {
            room = hi_[j] - x_[j];
            up = true;
          } else if (rate < 0 && lo_[j] > -kInf) {
            room = x_[j] - lo_[j];
            up = false;
          } else {
            return;
          }
          double t = std::max(0.0, room) / std::fabs(rate);
          if (t > tmax + (o.bland ? 1e-12 : 0)) return;
          bool better = o.bland ? (r < 0 || j < head_[r]) : std::fabs(rate) > bestPivot;
          if (better) {
            bestPivot = std::fabs(rate);
            r = s;
            step = t;
            toUpper = up;
          }
        });
    }
    if (range <= step) {
      if (range >= kInf) {
        if (phase1) return Status::Failed;
        if (lu_.updates() > 0) {
          refactor();
          computePrimals();
          duals = false;
          if (++failures < 20) continue;
        }
        ray_.assign(n_, 0.0);
        if (q < n_) ray_[q] = dir;
        col_.forEach([&](int s, double v) {
          if (head_[s] < n_) ray_[head_[s]] = -dir * v;
        });
        return Status::Unbounded;
      }
      col_.forEach([&](int s, double v) { x_[head_[s]] -= dir * range * v; });
      at_[q] = at_[q] == At::Lower ? At::Upper : At::Lower;
      x_[q] = at_[q] == At::Lower ? lo_[q] : hi_[q];
      ++iter_;
      continue;
    }
    double pivot = col_.a[r];
    if (std::fabs(pivot) < 1e-7 && lu_.updates() > 0) {
      refactor();
      computePrimals();
      duals = false;
      if (++failures > 50) return Status::Failed;
      continue;
    }
    int leave = head_[r];
    // Row of the tableau, for the reduced costs and the devex weights.
    rho_.clear();
    rho_.a[r] = 1;
    rho_.idx.push_back(r);
    lu_.btran(rho_);
    priceRow(rho_, alpha, nz);
    double check = alpha[q];
    if (std::fabs(check - pivot) > 1e-6 * (1 + std::fabs(pivot)) && lu_.updates() > 0) {
      refactor();
      computePrimals();
      duals = false;
      if (++failures > 50) return Status::Failed;
      continue;
    }
    if (!phase1) {
      double theta = dj_[q] / pivot;
      for (int j : nz) dj_[j] -= theta * alpha[j];
      dj_[q] = 0;
      dj_[leave] = -theta;
    }
    double wq = devex_[q], big = 0;
    for (int j : nz) {
      double k = alpha[j] / pivot;
      devex_[j] = std::max(devex_[j], k * k * wq);
      big = std::max(big, devex_[j]);
    }
    devex_[leave] = std::max(wq / (pivot * pivot), 1.0);
    if (big > 1e9) std::fill(devex_.begin(), devex_.end(), 1.0);

    col_.forEach([&](int s, double v) { x_[head_[s]] -= dir * step * v; });
    x_[q] += dir * step;
    at_[leave] = toUpper ? At::Upper : At::Lower;
    x_[leave] = toUpper ? hi_[leave] : lo_[leave];
    slotOf_[leave] = -1;
    at_[q] = At::Basic;
    head_[r] = q;
    slotOf_[q] = r;
    dseValid_ = false;
    ++iter_;
    if (!lu_.update(r, pivot)) {
      refactor();
      computePrimals();
      duals = false;
    }
  }
}

// Crossover: start from any point of the polytope (an interior point solution, say). Basis columns
// are the variables furthest from their bounds; the remaining strictly interior variables are
// pushed to a bound one at a time, entering the basis when something blocks them.
Status Simplex::pushFrom(const std::vector<double>& x, const std::vector<double>& activity, const SimplexOptions& o) {
  std::vector<double> dist(N_);
  auto value = [&](int j) { return j < n_ ? x[j] : activity[j - n_]; };
  for (int j = 0; j < N_; ++j) {
    double v = value(j);
    dist[j] = std::min(v - lo_[j], hi_[j] - v);
    if (lo_[j] <= -kInf && hi_[j] >= kInf) dist[j] = kInf;
  }
  // Greedy basis: add columns in order of decreasing distance while they stay independent.
  std::vector<int> order(N_);
  for (int j = 0; j < N_; ++j) order[j] = j;
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
    if (dist[a] != dist[b]) return dist[a] > dist[b];
    return a > b;
  });
  std::vector<char> blocked(N_, 0);
  std::vector<int> trial;
  for (int round = 0; round < 40; ++round) {
    trial.clear();
    for (int j : order)
      if (!blocked[j] && static_cast<int>(trial.size()) < m_) trial.push_back(j);
    if (static_cast<int>(trial.size()) < m_) break;
    auto out = lu_.factor(*d_, trial);
    if (out.empty()) break;
    for (int j : out) blocked[j] = 1;
  }
  std::fill(slotOf_.begin(), slotOf_.end(), -1);
  head_ = trial;
  if (static_cast<int>(head_.size()) < m_) {
    slackBasis();
  }
  for (int j = 0; j < N_; ++j) {
    double v = value(j);
    at_[j] = hi_[j] < kInf && (lo_[j] <= -kInf || hi_[j] - v < v - lo_[j]) ? At::Upper : At::Lower;
    if (lo_[j] <= -kInf && hi_[j] >= kInf) at_[j] = At::Free;
  }
  for (int s = 0; s < m_; ++s) at_[head_[s]] = At::Basic;
  factored_ = false;
  dseValid_ = false;
  refactor();
  std::vector<int> super;
  for (int j = 0; j < N_; ++j) {
    if (at_[j] == At::Basic) continue;
    double v = std::clamp(value(j), lo_[j], hi_[j]);
    if (dist[j] > 1e-9 * (1 + std::fabs(v)) && dist[j] < kInf) {
      super.push_back(j);
      x_[j] = v;
    } else {
      placeNonbasic(j);
      if (at_[j] == At::Free) {
        x_[j] = v;
        if (v != 0) super.push_back(j);
      }
    }
  }
  computePrimals();
  for (int j : super) {
    for (int guard = 0; guard < 4; ++guard) {
      double goal = at_[j] == At::Upper ? hi_[j] : at_[j] == At::Lower ? lo_[j] : 0;
      double move = goal - x_[j];
      if (move == 0) break;
      double dir = move > 0 ? 1 : -1;
      loadColumn(j, col_);
      lu_.ftran(col_, true);
      double step = std::fabs(move), bestPivot = 0;
      int r = -1;
      bool toUpper = false;
      double tmax = kInf;
      col_.forEach([&](int s, double v) {
        int k = head_[s];
        double rate = -dir * v;
        if (std::fabs(rate) < 1e-7) return;
        if (rate > 0 && hi_[k] < kInf) tmax = std::min(tmax, (std::max(0.0, hi_[k] - x_[k]) + o.primalTol) / rate);
        if (rate < 0 && lo_[k] > -kInf) tmax = std::min(tmax, (std::max(0.0, x_[k] - lo_[k]) + o.primalTol) / -rate);
      });
      if (tmax < step)
        col_.forEach([&](int s, double v) {
          int k = head_[s];
          double rate = -dir * v;
          if (std::fabs(rate) < 1e-7) return;
          double room = rate > 0 ? hi_[k] - x_[k] : x_[k] - lo_[k];
          if (room >= kInf) return;
          double t = std::max(0.0, room) / std::fabs(rate);
          if (t <= tmax && std::fabs(rate) > bestPivot) {
            bestPivot = std::fabs(rate);
            r = s;
            toUpper = rate > 0;
          }
        });
      if (r < 0) {
        col_.forEach([&](int s, double v) { x_[head_[s]] -= dir * step * v; });
        x_[j] = goal;
        break;
      }
      int leave = head_[r];
      double pivot = col_.a[r];
      double room = toUpper ? hi_[leave] - x_[leave] : x_[leave] - lo_[leave];
      step = std::min(step, std::max(0.0, room) / bestPivot);
      col_.forEach([&](int s, double v) { x_[head_[s]] -= dir * step * v; });
      x_[j] += dir * step;
      at_[leave] = toUpper ? At::Upper : At::Lower;
      placeNonbasic(leave);
      slotOf_[leave] = -1;
      at_[j] = At::Basic;
      head_[r] = j;
      slotOf_[j] = r;
      ++iter_;
      if (!lu_.update(r, pivot) || lu_.wantsRefactor()) {
        refactor();
        computePrimals();
      }
      break;
    }
  }
  refactor();
  for (int j = 0; j < N_; ++j) placeNonbasic(j);
  return primal(o);
}

}  // namespace fg
