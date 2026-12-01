#include "lp/simplex.hpp"

#include <algorithm>
#include <cmath>

namespace fg {

const char* statusName(Status s) {
  switch (s) {
    case Status::Optimal: return "optimal";
    case Status::Infeasible: return "infeasible";
    case Status::Unbounded: return "unbounded";
    case Status::IterLimit: return "limit";
    case Status::Cutoff: return "cutoff";
    case Status::Failed: return "failed";
  }
  return "?";
}

double Simplex::rnd() {
  seed_ ^= seed_ << 13;
  seed_ ^= seed_ >> 7;
  seed_ ^= seed_ << 17;
  return static_cast<double>(seed_ >> 11) * 0x1.0p-53;
}

void Simplex::load(const LpData& d) {
  d_ = &d;
  n_ = d.n;
  m_ = d.m;
  N_ = n_ + m_;
  lo0_ = d.lo;
  hi0_ = d.hi;
  lo0_.insert(lo0_.end(), d.rlo.begin(), d.rlo.end());
  hi0_.insert(hi0_.end(), d.rhi.begin(), d.rhi.end());
  cost0_ = d.cost;
  cost0_.resize(N_, 0.0);
  lo_ = lo0_;
  hi_ = hi0_;
  cost_ = cost0_;
  x_.assign(N_, 0);
  dj_.assign(N_, 0);
  y_.assign(m_, 0);
  at_.assign(N_, At::Lower);
  slotOf_.assign(N_, -1);
  for (SVec* v : {&rho_, &col_, &tau_, &flip_, &work_}) v->resize(m_);
  costsChanged_ = boundsChanged_ = false;
  iter_ = 0;
  slackBasis();
}

void Simplex::placeNonbasic(int j) {
  double l = lo_[j], h = hi_[j];
  if (at_[j] == At::Basic) return;
  if (at_[j] == At::Free && (l > -kInf || h < kInf)) at_[j] = At::Lower;
  if (at_[j] == At::Lower && l <= -kInf) at_[j] = h < kInf ? At::Upper : At::Free;
  if (at_[j] == At::Upper && h >= kInf) at_[j] = l > -kInf ? At::Lower : At::Free;
  x_[j] = at_[j] == At::Lower ? l : at_[j] == At::Upper ? h : 0;
}

void Simplex::slackBasis() {
  head_.resize(m_);
  for (int j = 0; j < n_; ++j) {
    slotOf_[j] = -1;
    at_[j] = At::Lower;
    if (lo_[j] > -kInf && hi_[j] < kInf && std::fabs(hi_[j]) < std::fabs(lo_[j])) at_[j] = At::Upper;
    placeNonbasic(j);
  }
  for (int i = 0; i < m_; ++i) {
    head_[i] = n_ + i;
    at_[n_ + i] = At::Basic;
    slotOf_[n_ + i] = i;
  }
  factored_ = false;
  dseValid_ = false;
}

void Simplex::setBasis(const Basis& b) {
  at_ = b.at;
  at_.resize(N_, At::Basic);
  head_.clear();
  std::fill(slotOf_.begin(), slotOf_.end(), -1);
  for (int j = 0; j < N_ && static_cast<int>(head_.size()) < m_; ++j)
    if (at_[j] == At::Basic) head_.push_back(j);
  int kept = head_.empty() ? -1 : head_.back();
  for (int j = kept + 1; j < N_; ++j)
    if (at_[j] == At::Basic) at_[j] = At::Lower;
  for (int i = 0; i < m_ && static_cast<int>(head_.size()) < m_; ++i)
    if (at_[n_ + i] != At::Basic) {
      at_[n_ + i] = At::Basic;
      head_.push_back(n_ + i);
    }
  for (int s = 0; s < m_; ++s) slotOf_[head_[s]] = s;
  for (int j = 0; j < N_; ++j) placeNonbasic(j);
  factored_ = false;
  dseValid_ = false;
}

Basis Simplex::basis() const { return {at_}; }

void Simplex::setColBounds(int j, double lo, double hi) {
  lo0_[j] = lo_[j] = lo;
  hi0_[j] = hi_[j] = hi;
  placeNonbasic(j);
}

void Simplex::setCost(const std::vector<double>& c) {
  std::copy(c.begin(), c.end(), cost0_.begin());
  cost_ = cost0_;
  costsChanged_ = false;
}

void Simplex::loadColumn(int j, SVec& v) const {
  v.clear();
  if (j >= n_) {
    v.a[j - n_] = -1;
    v.idx.push_back(j - n_);
    return;
  }
  for (int k = d_->start[j]; k < d_->start[j + 1]; ++k) {
    v.a[d_->index[k]] = d_->value[k];
    v.idx.push_back(d_->index[k]);
  }
}

void Simplex::refactor() {
  std::vector<int> old = head_;
  auto displaced = lu_.factor(*d_, head_);
  if (dseValid_) {  // weights belong to variables, not slots
    std::vector<double> byVar(N_, 1.0);
    for (int s = 0; s < m_; ++s) byVar[old[s]] = dse_[s];
    for (int s = 0; s < m_; ++s) dse_[s] = byVar[head_[s]];
  }
  for (int j : displaced) {
    slotOf_[j] = -1;
    double v = x_[j];
    at_[j] = At::Lower;
    if (lo_[j] > -kInf && hi_[j] < kInf && std::fabs(v - hi_[j]) < std::fabs(v - lo_[j])) at_[j] = At::Upper;
  }
  for (int s = 0; s < m_; ++s) {
    slotOf_[head_[s]] = s;
    at_[head_[s]] = At::Basic;
  }
  for (int j : displaced) placeNonbasic(j);
  factored_ = true;
}

void Simplex::computePrimals() {
  work_.clear();
  work_.sparse = false;
  for (int j = 0; j < n_; ++j) {
    if (at_[j] == At::Basic || x_[j] == 0) continue;
    for (int k = d_->start[j]; k < d_->start[j + 1]; ++k) work_.a[d_->index[k]] -= d_->value[k] * x_[j];
  }
  for (int i = 0; i < m_; ++i)
    if (at_[n_ + i] != At::Basic) work_.a[i] += x_[n_ + i];
  lu_.ftran(work_);
  for (int s = 0; s < m_; ++s) x_[head_[s]] = work_.a[s];
}

void Simplex::computeDuals() {
  work_.clear();
  work_.sparse = false;
  for (int s = 0; s < m_; ++s) work_.a[s] = cost_[head_[s]];
  lu_.btran(work_);
  y_ = work_.a;
  for (int j = 0; j < n_; ++j) {
    if (at_[j] == At::Basic) {
      dj_[j] = 0;
      continue;
    }
    double v = cost_[j];
    for (int k = d_->start[j]; k < d_->start[j + 1]; ++k) v -= y_[d_->index[k]] * d_->value[k];
    dj_[j] = v;
  }
  for (int i = 0; i < m_; ++i) dj_[n_ + i] = at_[n_ + i] == At::Basic ? 0 : cost_[n_ + i] + y_[i];
}

// alpha_j = rho' a_j for every nonbasic j; nz lists the candidates.
void Simplex::priceRow(const SVec& rho, std::vector<double>& alpha, std::vector<int>& nz) {
  for (int j : nz) alpha[j] = 0;
  nz.clear();
  size_t count = 0;
  if (rho.sparse) count = rho.idx.size();
  else
    for (double v : rho.a) count += v != 0;
  if (count * 4 < static_cast<size_t>(m_)) {
    rho.forEach([&](int i, double r) {
      if (std::fabs(r) < 1e-14) return;
      for (int k = d_->rstart[i]; k < d_->rstart[i + 1]; ++k) {
        int j = d_->rindex[k];
        if (at_[j] == At::Basic) continue;
        if (alpha[j] == 0) {
          nz.push_back(j);
          alpha[j] = 1e-100;
        }
        alpha[j] += r * d_->rvalue[k];
      }
      if (at_[n_ + i] != At::Basic) {
        alpha[n_ + i] = -r;
        nz.push_back(n_ + i);
      }
    });
  } else {
    for (int j = 0; j < n_; ++j) {
      if (at_[j] == At::Basic) continue;
      double v = 0;
      for (int k = d_->start[j]; k < d_->start[j + 1]; ++k) v += rho.a[d_->index[k]] * d_->value[k];
      if (v != 0) {
        alpha[j] = v;
        nz.push_back(j);
      }
    }
    for (int i = 0; i < m_; ++i)
      if (at_[n_ + i] != At::Basic && rho.a[i] != 0) {
        alpha[n_ + i] = -rho.a[i];
        nz.push_back(n_ + i);
      }
  }
}

double Simplex::infeasibility(int j, double tol) const {
  if (x_[j] < lo_[j] - tol) return lo_[j] - x_[j];
  if (x_[j] > hi_[j] + tol) return x_[j] - hi_[j];
  return 0;
}

double Simplex::sumInfeasibility(double tol) const {
  double s = 0;
  for (int j : head_) s += infeasibility(j, tol);
  return s;
}

bool Simplex::dualFeasible(double tol) const {
  for (int j = 0; j < N_; ++j) {
    if (at_[j] == At::Basic || lo_[j] == hi_[j]) continue;
    if (at_[j] != At::Upper && dj_[j] < -tol) return false;
    if (at_[j] != At::Lower && dj_[j] > tol) return false;
  }
  return true;
}

// Flips boxed variables, shifts the costs of the others.
void Simplex::makeDualFeasible(double tol) {
  for (int j = 0; j < N_; ++j) {
    if (at_[j] == At::Basic || lo_[j] == hi_[j]) continue;
    bool boxed = lo_[j] > -kInf && hi_[j] < kInf;
    if (boxed) {
      if (at_[j] == At::Lower && dj_[j] < -tol) at_[j] = At::Upper;
      else if (at_[j] == At::Upper && dj_[j] > tol) at_[j] = At::Lower;
      x_[j] = at_[j] == At::Lower ? lo_[j] : hi_[j];
    } else if ((at_[j] != At::Upper && dj_[j] < -tol) || (at_[j] != At::Lower && dj_[j] > tol)) {
      cost_[j] -= dj_[j];
      dj_[j] = 0;
      costsChanged_ = true;
    }
  }
}

void Simplex::perturbCosts() {
  double scale = 0;
  for (int j = 0; j < n_; ++j) scale = std::max(scale, std::fabs(cost_[j]));
  double base = 5e-7 * std::clamp(scale, 1e-2, 1e3);
  for (int j = 0; j < N_; ++j) {
    double r = rnd();
    if (lo_[j] == hi_[j] || at_[j] == At::Free) continue;
    double amount = (1 + r) * base * (1 + std::fabs(cost_[j]) / std::max(scale, 1e-9));
    if (j >= n_) amount *= 1e-3;
    if (at_[j] == At::Basic) {
      if (lo_[j] > -kInf && hi_[j] >= kInf) cost_[j] += amount;
      else if (hi_[j] < kInf && lo_[j] <= -kInf) cost_[j] -= amount;
      else if (lo_[j] > -kInf) cost_[j] += r < 0.5 ? amount : -amount;
    } else {
      cost_[j] += at_[j] == At::Upper ? -amount : amount;
    }
  }
  costsChanged_ = true;
}

void Simplex::restoreCosts() {
  cost_ = cost0_;
  costsChanged_ = false;
}

void Simplex::perturbBounds() {
  for (int j = 0; j < N_; ++j) {
    double r = rnd(), q = rnd();
    if (lo_[j] > -kInf) lo_[j] -= (0.5 + r) * 1e-6 * (1 + std::min(1e3, std::fabs(lo_[j])));
    if (hi_[j] < kInf) hi_[j] += (0.5 + q) * 1e-6 * (1 + std::min(1e3, std::fabs(hi_[j])));
    if (at_[j] != At::Basic) placeNonbasic(j);
  }
  boundsChanged_ = true;
}

void Simplex::restoreBounds() {
  lo_ = lo0_;
  hi_ = hi0_;
  for (int j = 0; j < N_; ++j) placeNonbasic(j);
  boundsChanged_ = false;
}

double Simplex::objective() const {
  double v = d_->offset;
  for (int j = 0; j < n_; ++j) v += cost0_[j] * x_[j];
  return v;
}

void Simplex::tableauRow(int slot, std::vector<double>& rho) {
  work_.clear();
  work_.a[slot] = 1;
  work_.idx.push_back(slot);
  lu_.btran(work_);
  rho = work_.a;
}

void Simplex::column(int j, std::vector<double>& out) {
  loadColumn(j, work_);
  lu_.ftran(work_);
  out = work_.a;
}

// Checks, in plain arithmetic and against the true bounds, that y proves infeasibility.
bool Simplex::farkasOk(std::vector<double>& y) const {
  double scale = 0;
  for (double v : y) scale = std::max(scale, std::fabs(v));
  if (scale == 0) return false;
  for (double& v : y) v /= scale;
  // sup over the box of (y'A x - y'r) must be negative; it is zero for any solution.
  double sup = 0, mag = 0;
  auto add = [&](double coef, double lo, double hi) {
    if (std::fabs(coef) < 1e-9) {
      double b = std::max(std::fabs(lo) < kInf ? std::fabs(lo) : 0, std::fabs(hi) < kInf ? std::fabs(hi) : 0);
      if (std::fabs(coef) * b < 1e-9) return true;
    }
    if (coef == 0) return true;
    double b = coef > 0 ? hi : lo;
    if (std::fabs(b) >= kInf) return std::fabs(coef) < 1e-9;
    sup += coef * b;
    mag += std::fabs(coef * b);
    return true;
  };
  std::vector<double> c(n_, 0.0);
  for (int i = 0; i < m_; ++i) {
    if (y[i] == 0) continue;
    if (!add(-y[i], lo0_[n_ + i], hi0_[n_ + i])) return false;
    for (int k = d_->rstart[i]; k < d_->rstart[i + 1]; ++k) c[d_->rindex[k]] += y[i] * d_->rvalue[k];
  }
  for (int j = 0; j < n_; ++j)
    if (!add(c[j], lo0_[j], hi0_[j])) return false;
  return sup < -1e-9 * (1 + mag);
}

LpResult Simplex::result(Status s) const {
  LpResult r;
  r.status = s;
  r.obj = objective();
  r.x.assign(x_.begin(), x_.begin() + n_);
  r.activity.assign(x_.begin() + n_, x_.end());
  r.y = y_;
  r.d.assign(dj_.begin(), dj_.begin() + n_);
  r.basis = basis();
  if (s == Status::Infeasible) r.farkas = farkas_;
  if (s == Status::Unbounded) r.ray = ray_;
  r.iterations = iter_;
  return r;
}

Status Simplex::solve(const SimplexOptions& o) {
  Status s = dual(o);
  if (s == Status::Failed) {
    slackBasis();
    s = primal(o);
  }
  return s;
}

}  // namespace fg
