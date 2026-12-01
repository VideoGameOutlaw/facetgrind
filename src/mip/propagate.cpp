// Bound propagation, probing, and their derivations.
#include <algorithm>
#include <cmath>
#include <map>

#include "mip/state.hpp"

namespace fg {

bool Mip::propagate(std::vector<double>& lo, std::vector<double>& hi, std::vector<int> seeds,
                    std::vector<BoundChange>& changes, int& badRow, bool& badHi) const {
  std::vector<char> queued(rows_.size(), 0);
  std::vector<int> queue;
  auto touch = [&](int col) {
    for (auto [r, v] : colRows_[col])
      if (!queued[r]) {
        queued[r] = 1;
        queue.push_back(r);
      }
  };
  if (seeds.empty())
    for (size_t r = 0; r < rows_.size(); ++r) {
      queued[r] = 1;
      queue.push_back(static_cast<int>(r));
    }
  for (int j : seeds) touch(j);
  size_t limit = changes.size() + 4 * static_cast<size_t>(n_) + 100;
  for (size_t at = 0; at < queue.size(); ++at) {
    int r = queue[at];
    queued[r] = 0;
    const GlobalRow& g = rows_[r];
    for (bool side : {true, false}) {
      double rhs = side ? g.hi : -g.lo;
      if (rhs >= kInf) continue;
      double sgn = side ? 1 : -1;
      double mn = 0;
      int infinite = 0;
      for (auto [j, v] : g.terms) {
        double a = sgn * v, b = a > 0 ? lo[j] : hi[j];
        if (std::fabs(b) >= kInf) ++infinite;
        else mn += a * b;
      }
      if (infinite == 0 && mn > rhs + 1e-6 * (1 + std::fabs(rhs))) {
        badRow = r;
        badHi = side;
        return false;
      }
      if (infinite > 1) continue;
      for (auto [j, v] : g.terms) {
        if (!isInt_[j]) continue;
        double a = sgn * v, b = a > 0 ? lo[j] : hi[j];
        bool own = std::fabs(b) >= kInf;
        if (infinite == 1 && !own) continue;
        double room = rhs - (own ? mn : mn - a * b);
        if (std::fabs(a) < 1e-7) continue;
        double limitValue = room / a;
        if (a > 0) {
          double nb = std::floor(limitValue + 1e-6);
          if (nb < hi[j] - 0.5) {
            hi[j] = nb;
            changes.push_back({j, true, nb, r, side});
            touch(j);
          }
        } else {
          double nb = std::ceil(limitValue - 1e-6);
          if (nb > lo[j] + 0.5) {
            lo[j] = nb;
            changes.push_back({j, false, nb, r, side});
            touch(j);
          }
        }
        if (lo[j] > hi[j]) {
          badRow = -1;  // the last change crossed a bound
          return false;
        }
        if (changes.size() > limit) return true;
        if (!own && infinite == 0) {  // a tightened bound can change this row's activity
          double nbound = a > 0 ? lo[j] : hi[j];
          if (nbound != b) mn += a * (nbound - b);
        }
      }
    }
  }
  return true;
}

int Mip::itemBound(int row, bool side, int col, const std::vector<int>& lo, const std::vector<int>& hi) {
  const GlobalRow& g = rows_[row];
  int rowItem = side ? g.idHi : g.idLo;
  if (rowItem < 0) return -1;
  Rational pivot(1);
  if (col >= 0) {
    bool found = false;
    for (auto& t : g.exact.terms)
      if (t.col == col) {
        pivot = t.v;
        found = true;
      }
    if (!found) return -1;
  }
  // side hi: sum a x <= b, so dividing by a positive pivot gives an upper bound.
  Sense s = side == (pivot.sign() > 0) ? Sense::Le : Sense::Ge;
  Rational inv = pivot.inverse();
  Multipliers m{{rowItem, inv}};
  for (auto& t : g.exact.terms) {
    if (t.col == col) continue;
    Rational delta = -(t.v * inv);
    bool useHi = (s == Sense::Le) == (delta.sign() > 0);
    int id = useHi ? hi[t.col] : lo[t.col];
    if (id < 0) return -1;
    m.push_back({id, delta});
  }
  if (col >= 0 && isInt_[col]) return log_.rnd(m, s);
  return log_.lin(m, s);
}

bool Mip::replay(const std::vector<BoundChange>& changes, std::vector<int>& lo, std::vector<int>& hi) {
  for (auto& c : changes) {
    int id = itemBound(c.row, c.rowHi, c.col, lo, hi);
    if (id < 0) return false;
    const Derived& d = log_.at(id);
    if ((d.sense == Sense::Le) != c.upper) return false;
    double v = d.rhs.toDouble();
    if (c.upper ? v > c.value + 1e-9 : v < c.value - 1e-9) return false;
    (c.upper ? hi : lo)[c.col] = id;
  }
  return true;
}

bool Mip::applyGlobal(int col, bool upper, int id) {
  const Derived& d = log_.at(id);
  const Bound& old = upper ? log_.hiOf(col) : log_.loOf(col);
  if (old && (upper ? d.rhs >= *old : d.rhs <= *old)) return true;
  if (upper) {
    log_.tightenHi(col, id);
    hi_[col] = d.rhs.toDouble();
    lp_.hi[col] = hi_[col];
  } else {
    log_.tightenLo(col, id);
    lo_[col] = d.rhs.toDouble();
    lp_.lo[col] = lo_[col];
  }
  ++st_.boundsTightened;
  if (log_.loOf(col) && log_.hiOf(col) && *log_.loOf(col) > *log_.hiOf(col)) {
    absurd_ = log_.lin({{log_.loId(col), Rational(1)}, {log_.hiId(col), Rational(-1)}});
    return false;
  }
  return true;
}

bool Mip::rootPropagate() {
  auto lo = lo_, hi = hi_;
  std::vector<BoundChange> ch;
  int badRow = -1;
  bool badHi = false;
  bool ok = propagate(lo, hi, {}, ch, badRow, badHi);
  auto loIds = std::vector<int>(n_), hiIds = std::vector<int>(n_);
  for (auto& c : ch) {
    for (int j = 0; j < n_; ++j) {
      loIds[j] = log_.loId(j);
      hiIds[j] = log_.hiId(j);
    }
    int id = itemBound(c.row, c.rowHi, c.col, loIds, hiIds);
    if (id < 0) return true;
    if ((log_.at(id).sense == Sense::Le) != c.upper) return true;
    if (!applyGlobal(c.col, c.upper, id)) return false;
  }
  if (!ok && badRow >= 0) {
    for (int j = 0; j < n_; ++j) {
      loIds[j] = log_.loId(j);
      hiIds[j] = log_.hiId(j);
    }
    int id = itemBound(badRow, badHi, -1, loIds, hiIds);
    if (id >= 0 && log_.isAbsurd(id)) {
      absurd_ = id;
      return false;
    }
  }
  return true;
}

// Tries both values of binaries. A contradiction fixes the variable; a bound that both values
// imply holds globally.
bool Mip::probe() {
  std::vector<std::pair<size_t, int>> order;
  for (int j = 0; j < n_; ++j)
    if (isInt_[j] && lo_[j] == 0 && hi_[j] == 1) order.push_back({colRows_[j].size(), j});
  std::stable_sort(order.begin(), order.end(), [](auto& a, auto& b) { return a.first > b.first; });
  if (order.size() > 150) order.resize(150);
  long budget = 8000;
  for (auto [w, j] : order) {
    if (lo_[j] == hi_[j]) continue;
    if (budget <= 0) break;
    ++st_.probes;
    std::vector<BoundChange> ch[2];
    std::vector<double> l[2], h[2];
    bool feasible[2];
    int badRow[2] = {-1, -1};
    bool badHi[2] = {false, false};
    for (int v = 0; v < 2; ++v) {
      l[v] = lo_;
      h[v] = hi_;
      l[v][j] = h[v][j] = v;
      feasible[v] = propagate(l[v], h[v], {j}, ch[v], badRow[v], badHi[v]);
      budget -= 10 + static_cast<long>(ch[v].size());
    }
    int mark = log_.size();
    auto [le, ge] = log_.split({{j, Rational(1)}}, Rational(0));
    std::vector<int> li[2], hi[2];
    for (int v = 0; v < 2; ++v) {
      li[v].resize(n_);
      hi[v].resize(n_);
      for (int k = 0; k < n_; ++k) {
        li[v][k] = log_.loId(k);
        hi[v][k] = log_.hiId(k);
      }
      (v ? li : hi)[v][j] = v ? ge : le;
    }
    bool used = false;
    for (int v = 0; v < 2 && !used; ++v) {
      if (feasible[v] || !replay(ch[v], li[v], hi[v])) continue;
      int bad;
      if (badRow[v] >= 0) {
        bad = itemBound(badRow[v], badHi[v], -1, li[v], hi[v]);
      } else {
        int c = ch[v].back().col;
        bad = log_.lin({{li[v][c], Rational(1)}, {hi[v][c], Rational(-1)}});
      }
      if (bad < 0 || !log_.isAbsurd(bad)) continue;
      // x = v is impossible, so the other assumption holds.
      int id = v == 0 ? log_.unsplit(bad, le, ge, ge, {{j, Rational(1)}}, Sense::Ge, Rational(1))
                      : log_.unsplit(le, le, bad, ge, {{j, Rational(1)}}, Sense::Le, Rational(0));
      used = true;
      if (!applyGlobal(j, v == 1, id)) return false;
    }
    if (!used && feasible[0] && feasible[1]) {
      std::map<std::pair<int, bool>, double> first;
      for (auto& c : ch[0]) first[{c.col, c.upper}] = c.value;
      bool common = false;
      for (auto& c : ch[1]) common |= first.count({c.col, c.upper}) > 0;
      if (common && ch[0].size() + ch[1].size() <= 120 && replay(ch[0], li[0], hi[0]) && replay(ch[1], li[1], hi[1])) {
        std::vector<std::pair<int, bool>> done;
        for (auto& c : ch[1]) {
          if (!first.count({c.col, c.upper})) continue;
          if (std::find(done.begin(), done.end(), std::pair<int, bool>(c.col, c.upper)) != done.end()) continue;
          done.push_back({c.col, c.upper});
          int a = (c.upper ? hi[0] : li[0])[c.col], b = (c.upper ? hi[1] : li[1])[c.col];
          Rational ra = log_.at(a).rhs, rb = log_.at(b).rhs;
          Rational r = c.upper ? (ra > rb ? ra : rb) : (ra < rb ? ra : rb);
          const Bound& old = c.upper ? log_.hiOf(c.col) : log_.loOf(c.col);
          if (old && (c.upper ? r >= *old : r <= *old)) continue;
          int id = log_.unsplit(a, le, b, ge, {{c.col, Rational(1)}}, c.upper ? Sense::Le : Sense::Ge, r);
          used = true;
          if (!applyGlobal(c.col, c.upper, id)) return false;
        }
      }
    }
    if (!used) log_.rollback(mark);
  }
  return true;
}

// A Farkas proof of an infeasible node, aggregated over global rows only, is a valid row that the
// node's bounds violate. It is kept for propagation.
bool Mip::addConflict(const std::vector<double>& y) {
  if (conflictCount_ >= 150) return false;
  double mx = 0;
  for (double v : y) mx = std::max(mx, std::fabs(v));
  if (mx == 0) return false;
  Multipliers m;
  for (size_t r = 0; r < y.size(); ++r) {
    double v = y[r] / mx;
    if (std::fabs(v) < 1e-7) continue;
    Rational q = Rational::approximate(v, 1 << 16);
    if (q.isZero()) continue;
    int id = q.sign() > 0 ? rows_[r].idLo : rows_[r].idHi;
    if (id < 0) return false;
    m.push_back({id, q});
  }
  if (m.empty() || m.size() > 200) return false;
  int mark = log_.size();
  int id = log_.lin(m);
  const Derived& d = log_.at(id);
  Row row;
  row.name = "conflict";
  for (auto& t : d.terms) {
    double v = t.v.toDouble();
    if (!isInt_[t.col] || std::fabs(v) < 1e-6 || t.v.bits() > 200) {
      log_.rollback(mark);
      return false;
    }
  }
  if (d.terms.empty() || d.terms.size() > 60) {
    log_.rollback(mark);
    return false;
  }
  row.terms = d.terms;
  row.lo = d.rhs;
  addRow(row, id, -1, true, false);
  ++conflictCount_;
  ++st_.conflictRows;
  return true;
}

}  // namespace fg
