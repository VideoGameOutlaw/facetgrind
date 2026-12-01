// Turns the finished search tree into exact derivations. Multipliers come from floating point and
// are rationalised; the linear combination is recomputed exactly, and whatever the rounding leaves
// over is absorbed by variable bounds. Leaves that still fall short get an exact LP, and if that is
// not enough they are branched further.
#include <algorithm>
#include <cmath>

#include "exact/exact_lp.hpp"
#include "mip/state.hpp"

namespace fg {

int Mip::dualItem(const std::vector<Rational>& y, const std::vector<int>& lo, const std::vector<int>& hi, bool withCost) {
  std::vector<Rational> d(n_);
  if (withCost)
    for (int j = 0; j < n_; ++j) d[j] = p_.maximize ? -p_.cols[j].cost : p_.cols[j].cost;
  Multipliers m;
  for (size_t r = 0; r < y.size(); ++r) {
    if (y[r].isZero()) continue;
    const GlobalRow& g = rows_[r];
    int id = y[r].sign() > 0 ? g.idLo : g.idHi;
    if (id < 0) return -1;
    m.push_back({id, y[r]});
    for (auto& t : g.exact.terms) d[t.col] -= y[r] * t.v;
  }
  for (int j = 0; j < n_; ++j) {
    int s = d[j].sign();
    if (s == 0) continue;
    int id = s > 0 ? lo[j] : hi[j];
    if (id < 0) return -1;
    m.push_back({id, d[j]});
  }
  return log_.lin(m);
}

namespace {
// Closes the gap between a proved bound and the target, with rounding on the objective grid.
// An item without the objective (cost false) can only close a leaf by being a contradiction.
int reach(ProofLog& log, int item, bool cost, const Rational* target, const Rational& grid) {
  if (item < 0) return -1;
  if (log.isAbsurd(item)) return item;
  if (!cost || !target) return -1;
  if (log.at(item).rhs < *target && !grid.isZero()) {
    int up = log.rnd({{item, grid.inverse()}});
    if (up >= 0) item = log.lin({{up, grid}});
  }
  if (log.at(item).rhs < *target) return -1;
  if (log.at(item).rhs > *target) item = log.weaken(item, *target);
  return item;
}
}  // namespace

int Mip::leafItem(const TreeNode& t, std::vector<int> lo, std::vector<int> hi, const Rational* target) {
  int mark = log_.size();
  if (t.byPropagation) {
    if (!replay(t.local, lo, hi)) {
      log_.rollback(mark);
      return -1;
    }
    int bad = -1;
    if (t.conflictRow >= 0) {
      bad = itemBound(t.conflictRow, t.conflictHi, -1, lo, hi);
    } else {
      for (int j = 0; j < n_ && bad < 0; ++j)
        if (lo[j] >= 0 && hi[j] >= 0 && log_.at(lo[j]).rhs > log_.at(hi[j]).rhs)
          bad = log_.lin({{lo[j], Rational(1)}, {hi[j], Rational(-1)}});
    }
    if (bad >= 0 && log_.isAbsurd(bad)) return bad;
    log_.rollback(mark);
    return -1;
  }
  if (t.y.empty()) return -1;
  double mx = 0;
  for (double v : t.y) mx = std::max(mx, std::fabs(v));
  for (int attempt = 0; attempt < 4; ++attempt) {
    bool withLocal = attempt % 2 == 1;
    auto l = lo, h = hi;
    if (withLocal) {
      if (t.local.empty() || !replay(t.local, l, h)) {
        log_.rollback(mark);
        continue;
      }
    }
    std::vector<Rational> y(rows_.size());
    for (size_t r = 0; r < t.y.size(); ++r) {
      double v = t.infeasible && mx > 0 ? t.y[r] / mx : t.y[r];
      if (std::fabs(v) < 1e-11) continue;
      Rational q = Rational::approximate(v, attempt < 2 ? 5000 : (1LL << 28));
      int id = q.sign() > 0 ? rows_[r].idLo : rows_[r].idHi;
      if (id >= 0) y[r] = q;
    }
    int item = reach(log_, dualItem(y, l, h, !t.infeasible), !t.infeasible, target, objGrid_);
    if (item >= 0) return item;
    log_.rollback(mark);
  }
  return -1;
}

int Mip::exactLeaf(const TreeNode& t, std::vector<int>& lo, std::vector<int>& hi, const Rational* target, int depthLeft) {
  ++st_.exactFallbacks;
  ExactLp e;
  e.offset = p_.maximize ? -p_.offset : p_.offset;
  for (int j = 0; j < n_; ++j) {
    e.cost.push_back(p_.maximize ? -p_.cols[j].cost : p_.cols[j].cost);
    e.lo.push_back(lo[j] >= 0 ? Bound(log_.at(lo[j]).rhs) : std::nullopt);
    e.hi.push_back(hi[j] >= 0 ? Bound(log_.at(hi[j]).rhs) : std::nullopt);
    if (e.lo[j] && e.hi[j] && *e.lo[j] > *e.hi[j])
      return log_.lin({{lo[j], Rational(1)}, {hi[j], Rational(-1)}});
  }
  for (int r : lpRows_) e.rows.push_back(rows_[r].exact);
  Basis b;
  if (t.basis) {
    b = *t.basis;
    b.at.resize(static_cast<size_t>(e.n() + e.m()), At::Basic);
  }
  ExactResult r = solveExact(e, b, 5000);
  std::vector<Rational> y(rows_.size());
  auto spread = [&](const std::vector<Rational>& v) {
    for (size_t i = 0; i < v.size(); ++i) y[lpRows_[i]] = v[i];
  };
  if (r.status == Status::Infeasible) {
    spread(r.farkas);
    return reach(log_, dualItem(y, lo, hi, false), false, target, objGrid_);
  }
  if (r.status != Status::Optimal) return -1;
  spread(r.y);
  int mark = log_.size();
  if (target) {
    int item = reach(log_, dualItem(y, lo, hi, true), true, target, objGrid_);
    if (item >= 0) return item;
    log_.rollback(mark);
  }
  int pick = -1;
  for (int j = 0; j < n_ && pick < 0; ++j)
    if (isInt_[j] && !r.x[j].isInteger()) pick = j;
  if (pick < 0) {  // a feasible point the floating point search missed, or a missing lazy row
    tryExact(r.x, "exact");
    return -1;
  }
  if (depthLeft <= 0) return -1;
  ++st_.exactBranchings;
  auto [le, ge] = log_.split({{pick, Rational(1)}}, r.x[pick].floor());
  TreeNode child;
  child.basis = std::make_shared<Basis>(r.basis);
  int saveHi = hi[pick], saveLo = lo[pick];
  hi[pick] = le;
  int a = exactLeaf(child, lo, hi, target, depthLeft - 1);
  hi[pick] = saveHi;
  if (a < 0) return -1;
  lo[pick] = ge;
  int c = exactLeaf(child, lo, hi, target, depthLeft - 1);
  lo[pick] = saveLo;
  if (c < 0) return -1;
  const Derived& shape = log_.at(log_.isAbsurd(a) ? c : a);
  std::vector<Term> terms = shape.terms;
  Rational rhs = shape.rhs;
  if (log_.isAbsurd(a) && log_.isAbsurd(c)) rhs = Rational(1);  // both are 0 >= something positive
  return log_.unsplit(a, le, c, ge, terms, Sense::Ge, rhs);
}

int Mip::certifyNode(int t, std::vector<int>& lo, std::vector<int>& hi, const Rational* target, int depthLeft) {
  const TreeNode& node = tree_[t];
  if (node.col < 0) {
    int item = leafItem(node, lo, hi, target);
    return item >= 0 ? item : exactLeaf(node, lo, hi, target, depthLeft);
  }
  int j = node.col;
  auto [le, ge] = log_.split({{j, Rational(1)}}, Rational(static_cast<long long>(node.split)));
  int saveHi = hi[j], saveLo = lo[j];
  hi[j] = le;
  int a = certifyNode(node.down, lo, hi, target, depthLeft);
  hi[j] = saveHi;
  if (a < 0) return -1;
  lo[j] = ge;
  int b = certifyNode(node.up, lo, hi, target, depthLeft);
  lo[j] = saveLo;
  if (b < 0) return -1;
  bool ca = log_.isAbsurd(a), cb = log_.isAbsurd(b);
  const Derived& shape = log_.at(ca ? b : a);
  std::vector<Term> terms = shape.terms;
  Rational rhs = shape.rhs;
  if (ca && cb) rhs = Rational(1);
  return log_.unsplit(a, le, b, ge, terms, Sense::Ge, rhs);
}

int Mip::certify(const Rational* target) {
  std::vector<int> lo(n_), hi(n_);
  for (int j = 0; j < n_; ++j) {
    lo[j] = log_.loId(j);
    hi[j] = log_.hiId(j);
  }
  int item = certifyNode(0, lo, hi, target, 200);
  // A purely absurd root with a solution at hand cannot happen; without target it is the goal.
  if (item >= 0 && target && log_.isAbsurd(item)) return -1;
  return item;
}

}  // namespace fg
