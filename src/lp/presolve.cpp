#include "lp/presolve.hpp"

#include <algorithm>
#include <cmath>

namespace fg {

namespace {
constexpr double kFeas = 1e-9;
void eraseKey(std::vector<std::pair<int, double>>& v, int key) {
  for (size_t k = 0; k < v.size(); ++k)
    if (v[k].first == key) {
      v.erase(v.begin() + static_cast<long>(k));
      return;
    }
}
double* findKey(std::vector<std::pair<int, double>>& v, int key) {
  for (auto& e : v)
    if (e.first == key) return &e.second;
  return nullptr;
}
}  // namespace

void Presolve::touchRow(int i) {
  if (!rowGone_[i] && !rowQueued_[i]) {
    rowQueued_[i] = 1;
    rowQ_.push_back(i);
  }
}
void Presolve::touchCol(int j) {
  if (!colGone_[j] && !colQueued_[j]) {
    colQueued_[j] = 1;
    colQ_.push_back(j);
  }
}

void Presolve::removeRow(int i) {
  for (auto [j, v] : rows_[i]) {
    eraseKey(cols_[j], i);
    touchCol(j);
  }
  rows_[i].clear();
  rowGone_[i] = 1;
}

void Presolve::removeCol(int j) {
  for (auto [i, v] : cols_[j]) {
    eraseKey(rows_[i], j);
    touchRow(i);
  }
  cols_[j].clear();
  colGone_[j] = 1;
}

void Presolve::fixCol(int j, double v) {
  Op op;
  op.kind = Kind::FixCol;
  op.col = j;
  op.value = v;
  op.cost = cost_[j];
  op.colTerms = cols_[j];
  for (auto [i, a] : cols_[j]) {
    if (rlo_[i] > -kInf) rlo_[i] -= a * v;
    if (rhi_[i] < kInf) rhi_[i] -= a * v;
  }
  offset_ += cost_[j] * v;
  ops_.push_back(std::move(op));
  removeCol(j);
}

bool Presolve::tighten(int j, double lo, double hi) {
  bool changed = false;
  if (lo > lo_[j]) {
    lo_[j] = lo;
    changed = true;
  }
  if (hi < hi_[j]) {
    hi_[j] = hi;
    changed = true;
  }
  if (lo_[j] > hi_[j]) {
    if (lo_[j] > hi_[j] + kFeas * (1 + std::fabs(hi_[j]))) {
      outcome_ = Outcome::Infeasible;
      return false;
    }
    lo_[j] = hi_[j] = 0.5 * (lo_[j] + hi_[j]);
  }
  if (changed) {
    touchCol(j);
    for (auto [i, a] : cols_[j]) touchRow(i);
  }
  return true;
}

bool Presolve::rowPass(int i) {
  auto& row = rows_[i];
  if (rlo_[i] > rhi_[i] + kFeas * (1 + std::fabs(rhi_[i]))) {
    outcome_ = Outcome::Infeasible;
    return false;
  }
  if (row.empty()) {
    if (rlo_[i] > kFeas || rhi_[i] < -kFeas) {
      outcome_ = Outcome::Infeasible;
      return false;
    }
    rowGone_[i] = 1;
    return true;
  }
  if (rlo_[i] <= -kInf && rhi_[i] >= kInf) {
    removeRow(i);
    return true;
  }
  if (row.size() == 1) {
    auto [j, a] = row[0];
    Op op;
    op.kind = Kind::SingletonRow;
    op.row = i;
    op.col = j;
    op.coef = a;
    double l = rlo_[i] > -kInf ? rlo_[i] / a : -kInf, h = rhi_[i] < kInf ? rhi_[i] / a : kInf;
    if (a < 0) {
      std::swap(l, h);
      if (rhi_[i] >= kInf) l = -kInf;
      if (rlo_[i] <= -kInf) h = kInf;
    }
    op.lo = lo_[j];
    op.hi = hi_[j];
    op.tightLo = l > lo_[j];
    op.tightHi = h < hi_[j];
    removeRow(i);
    ops_.push_back(std::move(op));
    return tighten(j, l, h);
  }
  // Activity range.
  double mn = 0, mx = 0;
  for (auto [j, a] : row) {
    double l = a > 0 ? lo_[j] : hi_[j], h = a > 0 ? hi_[j] : lo_[j];
    mn = std::fabs(l) >= kInf || mn <= -kInf ? -kInf : mn + a * l;
    mx = std::fabs(h) >= kInf || mx >= kInf ? kInf : mx + a * h;
  }
  double scale = kFeas * (1 + std::min(std::fabs(rlo_[i]), std::fabs(rhi_[i])));
  if (mn > rhi_[i] + 100 * scale || mx < rlo_[i] - 100 * scale) {
    outcome_ = Outcome::Infeasible;
    return false;
  }
  if (mn >= rlo_[i] && mx <= rhi_[i]) {
    removeRow(i);
    return true;
  }
  bool forceLow = mn > -kInf && mn >= rhi_[i], forceHigh = mx < kInf && mx <= rlo_[i];
  if (forceLow || forceHigh) {
    Op op;
    op.kind = Kind::ForcingRow;
    op.row = i;
    op.rowTerms = row;
    op.coef = forceLow ? 1 : -1;
    std::vector<std::pair<int, double>> fix;
    for (auto [j, a] : row) {
      bool upper = (a > 0) != forceLow;
      op.atUpper.push_back(upper);
      fix.push_back({j, upper ? hi_[j] : lo_[j]});
    }
    // The columns are fixed while the row is still there, so that their reduced costs include it.
    for (auto [j, v] : fix) fixCol(j, v);
    rowGone_[i] = 1;
    ops_.push_back(std::move(op));
    return true;
  }
  if (row.size() == 2 && rlo_[i] == rhi_[i]) {
    auto [j, a] = row[0];
    auto [k, b] = row[1];
    if (cols_[j].size() > cols_[k].size() || (cols_[j].size() == cols_[k].size() && std::fabs(a) < std::fabs(b))) {
      std::swap(j, k);
      std::swap(a, b);
    }
    if (cols_[j].size() > 4 || std::fabs(a) < 1e-3 * std::fabs(b) || std::fabs(a) > 1e3 * std::fabs(b)) return true;
    // x_j = (rhs - b x_k) / a
    Op op;
    op.kind = Kind::Doubleton;
    op.row = i;
    op.col = j;
    op.other = k;
    op.coef = a;
    op.coefOther = b;
    op.value = rlo_[i];
    op.cost = cost_[j];
    op.lo = lo_[k];
    op.hi = hi_[k];
    double rhs = rlo_[i];
    double l1 = lo_[j] > -kInf ? (rhs - a * lo_[j]) / b : 0, l2 = hi_[j] < kInf ? (rhs - a * hi_[j]) / b : 0;
    double nl = -kInf, nh = kInf;
    if (a / b > 0) {
      if (hi_[j] < kInf) nl = l2;
      if (lo_[j] > -kInf) nh = l1;
    } else {
      if (lo_[j] > -kInf) nl = l1;
      if (hi_[j] < kInf) nh = l2;
    }
    op.tightLo = nl > lo_[k];
    op.tightHi = nh < hi_[k];
    removeRow(i);
    op.colTerms = cols_[j];
    Vec terms = cols_[j];
    removeCol(j);
    for (auto [r, v] : terms) {
      double add = -v * b / a;
      double sh = v * rhs / a;
      if (rlo_[r] > -kInf) rlo_[r] -= sh;
      if (rhi_[r] < kInf) rhi_[r] -= sh;
      if (double* e = findKey(rows_[r], k)) {
        *e += add;
        if (std::fabs(*e) < 1e-12 * (1 + std::fabs(add))) {
          eraseKey(rows_[r], k);
          eraseKey(cols_[k], r);
        } else {
          *findKey(cols_[k], r) = *e;
        }
      } else {
        rows_[r].push_back({k, add});
        cols_[k].push_back({r, add});
      }
      touchRow(r);
    }
    offset_ += op.cost * rhs / a;
    cost_[k] -= op.cost * b / a;
    ops_.push_back(std::move(op));
    touchCol(k);
    return tighten(k, nl, nh);
  }
  return true;
}

bool Presolve::colPass(int j) {
  if (lo_[j] == hi_[j]) {
    fixCol(j, lo_[j]);
    return true;
  }
  auto& col = cols_[j];
  // Dual fixing: can the variable always move one way without hurting?
  bool downOk = true, upOk = true;
  for (auto [i, a] : col) {
    bool hasLo = rlo_[i] > -kInf, hasHi = rhi_[i] < kInf;
    if (a > 0 ? hasLo : hasHi) downOk = false;
    if (a > 0 ? hasHi : hasLo) upOk = false;
  }
  if (cost_[j] >= 0 && downOk) {
    if (lo_[j] > -kInf) {
      fixCol(j, lo_[j]);
      return true;
    }
    if (cost_[j] == 0 && col.empty()) {
      fixCol(j, hi_[j] < kInf ? std::min(hi_[j], 0.0) : 0);
      return true;
    }
    if (cost_[j] > 0) {
      outcome_ = Outcome::Unbounded;  // or infeasible: the caller solves the original to tell
      return false;
    }
  }
  if (cost_[j] <= 0 && upOk) {
    if (hi_[j] < kInf) {
      fixCol(j, hi_[j]);
      return true;
    }
    if (cost_[j] < 0) {
      outcome_ = Outcome::Unbounded;
      return false;
    }
    if (col.empty()) {
      fixCol(j, lo_[j] > -kInf ? std::max(lo_[j], 0.0) : 0);
      return true;
    }
  }
  // Column singleton that its row already keeps within its bounds.
  if (col.size() == 1) {
    auto [i, a] = col[0];
    auto& row = rows_[i];
    if (row.size() < 2) return true;
    double biggest = 0, mn = 0, mx = 0;
    for (auto [k, v] : row) {
      biggest = std::max(biggest, std::fabs(v));
      if (k == j) continue;
      double l = v > 0 ? lo_[k] : hi_[k], h = v > 0 ? hi_[k] : lo_[k];
      mn = std::fabs(l) >= kInf || mn <= -kInf ? -kInf : mn + v * l;
      mx = std::fabs(h) >= kInf || mx >= kInf ? kInf : mx + v * h;
    }
    if (std::fabs(a) < 1e-2 * biggest) return true;
    // a x_j lies in [rlo - mx, rhi - mn].
    double l = rlo_[i] > -kInf && mx < kInf ? rlo_[i] - mx : -kInf;
    double h = rhi_[i] < kInf && mn > -kInf ? rhi_[i] - mn : kInf;
    if (a > 0) {
      if (l > -kInf) l /= a;
      if (h < kInf) h /= a;
    } else {
      double nl = h < kInf ? h / a : -kInf, nh = l > -kInf ? l / a : kInf;
      l = nl;
      h = nh;
    }
    if (l < lo_[j] || h > hi_[j]) return true;
    double y = cost_[j] / a;
    double rhs;
    if (rlo_[i] == rhi_[i]) rhs = rlo_[i];
    else if (y > 0 && rlo_[i] > -kInf) rhs = rlo_[i];
    else if (y < 0 && rhi_[i] < kInf) rhs = rhi_[i];
    else if (y == 0) rhs = rlo_[i] > -kInf ? rlo_[i] : rhi_[i];
    else return true;
    Op op;
    op.kind = Kind::FreeColumn;
    op.row = i;
    op.col = j;
    op.coef = a;
    op.value = rhs;
    op.cost = cost_[j];
    op.rowTerms = row;
    offset_ += y * rhs;
    Vec terms = row;
    removeRow(i);
    removeCol(j);
    for (auto [k, v] : terms)
      if (k != j) {
        cost_[k] -= y * v;
        if (std::fabs(cost_[k]) < 1e-13 * (1 + std::fabs(y * v))) cost_[k] = 0;
        touchCol(k);
      }
    ops_.push_back(std::move(op));
  }
  return true;
}

Presolve::Outcome Presolve::run(const LpData& d) {
  d_ = &d;
  cost_ = d.cost;
  lo_ = d.lo;
  hi_ = d.hi;
  rlo_ = d.rlo;
  rhi_ = d.rhi;
  offset_ = d.offset;
  rows_.assign(d.m, {});
  cols_.assign(d.n, {});
  rowGone_.assign(d.m, 0);
  colGone_.assign(d.n, 0);
  rowQueued_.assign(d.m, 0);
  colQueued_.assign(d.n, 0);
  for (int j = 0; j < d.n; ++j)
    for (int k = d.start[j]; k < d.start[j + 1]; ++k) {
      cols_[j].push_back({d.index[k], d.value[k]});
      rows_[d.index[k]].push_back({j, d.value[k]});
    }
  for (int j = 0; j < d.n; ++j)
    if (lo_[j] > hi_[j]) return outcome_ = Outcome::Infeasible;
  for (int i = 0; i < d.m; ++i) touchRow(i);
  for (int j = 0; j < d.n; ++j) touchCol(j);
  while (!rowQ_.empty() || !colQ_.empty()) {
    auto rq = std::move(rowQ_);
    rowQ_.clear();
    for (int i : rq) {
      rowQueued_[i] = 0;
      if (!rowGone_[i] && !rowPass(i)) return outcome_;
    }
    auto cq = std::move(colQ_);
    colQ_.clear();
    for (int j : cq) {
      colQueued_[j] = 0;
      if (!colGone_[j] && !colPass(j)) return outcome_;
    }
  }
  // Emit what is left.
  out_ = LpData{};
  out_.negated = d.negated;
  out_.offset = offset_;
  std::vector<int> newRow(d.m, -1);
  for (int i = 0; i < d.m; ++i)
    if (!rowGone_[i]) {
      newRow[i] = out_.m++;
      rowMap_.push_back(i);
      out_.rlo.push_back(rlo_[i]);
      out_.rhi.push_back(rhi_[i]);
    }
  out_.start.push_back(0);
  for (int j = 0; j < d.n; ++j)
    if (!colGone_[j]) {
      ++out_.n;
      colMap_.push_back(j);
      out_.cost.push_back(cost_[j]);
      out_.lo.push_back(lo_[j]);
      out_.hi.push_back(hi_[j]);
      auto c = cols_[j];
      std::sort(c.begin(), c.end());
      for (auto [i, v] : c) {
        out_.index.push_back(newRow[i]);
        out_.value.push_back(v);
      }
      out_.start.push_back(static_cast<int>(out_.index.size()));
    }
  out_.buildRows();
  return Outcome::Reduced;
}

void Presolve::postsolve(LpResult& r) const {
  const LpData& d = *d_;
  std::vector<double> x(d.n, 0.0), y(d.m, 0.0), rc(d.n, 0.0);
  for (int j = 0; j < out_.n; ++j) {
    x[colMap_[j]] = r.x[j];
    rc[colMap_[j]] = r.d[j];
  }
  for (int i = 0; i < out_.m; ++i) y[rowMap_[i]] = r.y[i];
  for (size_t t = ops_.size(); t-- > 0;) {
    const Op& op = ops_[t];
    switch (op.kind) {
      case Kind::FixCol: {
        x[op.col] = op.value;
        double v = op.cost;
        for (auto [i, a] : op.colTerms) v -= y[i] * a;
        rc[op.col] = v;
        break;
      }
      case Kind::SingletonRow: {
        double dj = rc[op.col];
        if ((dj > 0 && op.tightLo) || (dj < 0 && op.tightHi)) {
          y[op.row] = dj / op.coef;
          rc[op.col] = 0;
        }
        break;
      }
      case Kind::ForcingRow: {
        // Runs before its FixCol operations: their reduced costs follow from this multiplier.
        // Compute the reduced costs without the row, then the smallest multiplier that mends them.
        double best = 0;
        for (size_t k = 0; k < op.rowTerms.size(); ++k) {
          auto [j, a] = op.rowTerms[k];
          double dj = 0;
          for (size_t s = t; s-- > 0;)
            if (ops_[s].kind == Kind::FixCol && ops_[s].col == j) {
              dj = ops_[s].cost;
              for (auto [i, v] : ops_[s].colTerms) dj -= y[i] * v;
              break;
            }
          bool bad = op.atUpper[k] ? dj > 0 : dj < 0;
          if (!bad) continue;
          double need = dj / a;  // dj - y a = 0
          if (std::fabs(need) > std::fabs(best)) best = need;
        }
        y[op.row] = best;
        break;
      }
      case Kind::FreeColumn: {
        double s = op.value;
        for (auto [k, v] : op.rowTerms)
          if (k != op.col) s -= v * x[k];
        x[op.col] = s / op.coef;
        y[op.row] = op.cost / op.coef;
        rc[op.col] = 0;
        break;
      }
      case Kind::Doubleton: {
        x[op.col] = (op.value - op.coefOther * x[op.other]) / op.coef;
        double dk = rc[op.other];
        double base = op.cost;  // reduced cost of col before this row's multiplier
        for (auto [i, v] : op.colTerms) base -= y[i] * v;
        bool fromCol = (dk > 0 && op.tightLo) || (dk < 0 && op.tightHi);
        if (!fromCol) {
          y[op.row] = base / op.coef;
          rc[op.col] = 0;
        } else {
          // rc[other] in the original is dk + (b/a) base - b y = 0.
          double yi = (dk + op.coefOther / op.coef * base) / op.coefOther;
          y[op.row] = yi;
          rc[op.other] = 0;
          rc[op.col] = base - yi * op.coef;
        }
        break;
      }
    }
  }
  r.x = std::move(x);
  r.y = std::move(y);
  r.activity.assign(d.m, 0.0);
  for (int i = 0; i < d.m; ++i)
    for (int k = d.rstart[i]; k < d.rstart[i + 1]; ++k) r.activity[i] += d.rvalue[k] * r.x[d.rindex[k]];
  r.d.assign(d.n, 0.0);
  r.obj = d.offset;
  for (int j = 0; j < d.n; ++j) {
    double v = d.cost[j];
    for (int k = d.start[j]; k < d.start[j + 1]; ++k) v -= r.y[d.index[k]] * d.value[k];
    r.d[j] = v;
    r.obj += d.cost[j] * r.x[j];
  }
  r.basis.at.clear();
}

}  // namespace fg
