// Primal active set method in rational arithmetic, for small problems on which the interior point
// result could not be turned into an exact one.
#include <algorithm>

#include "exact/exact_lp.hpp"
#include "lp/lp_solve.hpp"
#include "qp/qp.hpp"

namespace fg {

namespace {

using Vec = std::vector<Rational>;

// Solves M z = b by elimination. Returns false when inconsistent; free unknowns are zero.
// With null given, stores a basis of the kernel there.
bool solveDense(std::vector<Vec> M, Vec b, size_t cols, Vec& z, std::vector<Vec>* null) {
  std::vector<int> pivotRow(cols, -1);
  size_t r = 0;
  for (size_t c = 0; c < cols && r < M.size(); ++c) {
    size_t p = r;
    while (p < M.size() && M[p][c].isZero()) ++p;
    if (p == M.size()) continue;
    std::swap(M[p], M[r]);
    std::swap(b[p], b[r]);
    Rational inv = M[r][c].inverse();
    for (size_t k = c; k < cols; ++k) M[r][k] *= inv;
    b[r] *= inv;
    for (size_t i = 0; i < M.size(); ++i) {
      if (i == r || M[i][c].isZero()) continue;
      Rational f = M[i][c];
      for (size_t k = c; k < cols; ++k)
        if (!M[r][k].isZero()) M[i][k] -= f * M[r][k];
      b[i] -= f * b[r];
    }
    pivotRow[c] = static_cast<int>(r++);
  }
  z.assign(cols, Rational());
  for (size_t c = 0; c < cols; ++c)
    if (pivotRow[c] >= 0) z[c] = b[static_cast<size_t>(pivotRow[c])];
  if (null) {
    null->clear();
    for (size_t c = 0; c < cols; ++c) {
      if (pivotRow[c] >= 0) continue;
      Vec v(cols);
      v[c] = Rational(1);
      for (size_t k = 0; k < cols; ++k)
        if (pivotRow[k] >= 0) v[k] = -M[static_cast<size_t>(pivotRow[k])][c];
      null->push_back(std::move(v));
    }
  }
  for (size_t i = r; i < M.size(); ++i)
    if (!b[i].isZero()) return false;
  return true;
}

struct Side {  // a x >= b (or = b)
  Vec a;
  Rational b;
  bool equality;
  int row, col;
  int sign;  // of the original side: +1 lower, -1 upper
};

}  // namespace

bool activeSetQp(const Problem& p, QpResult& r) {
  size_t n = p.cols.size();
  if (n + p.rows.size() > 60) return false;
  Rational s(p.maximize ? -1 : 1);
  std::vector<Vec> Q(n, Vec(n));
  for (auto& t : p.quad) {
    if (t.i == t.j) {
      Q[t.i][t.i] += s * t.v * Rational(2);
    } else {
      Q[t.i][t.j] += s * t.v;
      Q[t.j][t.i] += s * t.v;
    }
  }
  std::vector<Side> sides;
  auto add = [&](Vec a, const Bound& lo, const Bound& hi, int row, int col) {
    if (lo && hi && *lo == *hi) {
      sides.push_back({std::move(a), *lo, true, row, col, 1});
      return;
    }
    if (lo) sides.push_back({a, *lo, false, row, col, 1});
    if (hi) {
      for (auto& v : a) v = -v;
      sides.push_back({std::move(a), -*hi, false, row, col, -1});
    }
  };
  for (size_t i = 0; i < p.rows.size(); ++i) {
    Vec a(n);
    for (auto& t : p.rows[i].terms) a[t.col] = t.v;
    add(std::move(a), p.rows[i].lo, p.rows[i].hi, static_cast<int>(i), -1);
  }
  for (size_t j = 0; j < n; ++j) {
    Vec a(n);
    a[j] = Rational(1);
    add(std::move(a), p.cols[j].lo, p.cols[j].hi, -1, static_cast<int>(j));
  }
  Problem f = p;
  f.quad.clear();
  for (auto& c : f.cols) c.cost = Rational();
  LpData d = LpData::from(f);
  ExactResult start = solveExact(ExactLp::from(f), solveLp(d).basis);
  if (start.status != Status::Optimal) return false;
  Vec x = start.x;
  std::vector<size_t> W;
  for (size_t k = 0; k < sides.size(); ++k) {
    if (!sides[k].equality) continue;
    // Keep only independent equations.
    std::vector<Vec> M(n, Vec(W.size()));
    for (size_t i = 0; i < n; ++i)
      for (size_t t = 0; t < W.size(); ++t) M[i][t] = sides[W[t]].a[i];
    Vec z;
    if (!solveDense(M, sides[k].a, W.size(), z, nullptr)) W.push_back(k);
  }
  auto dot = [&](const Vec& a, const Vec& b) {
    Rational v;
    for (size_t i = 0; i < n; ++i)
      if (!a[i].isZero() && !b[i].isZero()) v += a[i] * b[i];
    return v;
  };
  for (int it = 0; it < 400; ++it) {
    Vec g(n);
    for (size_t i = 0; i < n; ++i) g[i] = s * p.cols[i].cost + dot(Q[i], x);
    size_t w = W.size(), N = n + w;
    std::vector<Vec> M(N, Vec(N));
    Vec rhs(N);
    for (size_t i = 0; i < n; ++i) {
      for (size_t j = 0; j < n; ++j) M[i][j] = Q[i][j];
      for (size_t t = 0; t < w; ++t) {
        M[i][n + t] = -sides[W[t]].a[i];
        M[n + t][i] = sides[W[t]].a[i];
      }
      rhs[i] = -g[i];
    }
    Vec z, step(n);
    bool full = solveDense(M, rhs, N, z, nullptr);
    if (full) {
      std::copy(z.begin(), z.begin() + static_cast<long>(n), step.begin());
    } else {
      // A direction without curvature that keeps the working set and lowers the objective.
      std::vector<Vec> K;
      for (size_t i = 0; i < n; ++i) K.push_back(Q[i]);
      for (size_t t : W) K.push_back(sides[t].a);
      std::vector<Vec> null;
      Vec dummy;
      solveDense(K, Vec(K.size()), n, dummy, &null);
      for (auto& v : null) {
        int sg = dot(g, v).sign();
        if (sg == 0) continue;
        step = v;
        if (sg > 0)
          for (auto& e : step) e = -e;
        break;
      }
    }
    bool zero = std::all_of(step.begin(), step.end(), [](const Rational& v) { return v.isZero(); });
    if (full && !zero && dot(g, step).isZero()) zero = true;
    if (zero) {
      // Stationary on the working set: look at the multipliers.
      size_t drop = w;
      for (size_t t = 0; t < w && drop == w; ++t)
        if (!sides[W[t]].equality && z[n + t].sign() < 0) drop = t;
      if (drop == w) {
        r.status = QpResult::Status::Optimal;
        r.exact = true;
        r.xExact = x;
        r.objExact = p.objective(x);
        r.obj = r.objExact.toDouble();
        r.x.clear();
        for (auto& v : x) r.x.push_back(v.toDouble());
        r.y.assign(p.rows.size(), 0.0);
        r.d.assign(n, 0.0);
        for (size_t t = 0; t < w; ++t) {
          double v = z[n + t].toDouble() * sides[W[t]].sign;
          if (sides[W[t]].row >= 0) r.y[sides[W[t]].row] += v;
          else r.d[sides[W[t]].col] += v;
        }
        r.kktResidual = 0;
        return true;
      }
      W.erase(W.begin() + static_cast<long>(drop));
      continue;
    }
    Rational best(1);
    bool limited = full;
    size_t block = sides.size();
    for (size_t k = 0; k < sides.size(); ++k) {
      if (sides[k].equality || std::find(W.begin(), W.end(), k) != W.end()) continue;
      Rational rate = dot(sides[k].a, step);
      if (rate.sign() >= 0) continue;
      Rational room = (dot(sides[k].a, x) - sides[k].b) / -rate;
      if (!limited || room < best) {
        best = room;
        block = k;
        limited = true;
      }
    }
    if (!limited) {
      r.status = QpResult::Status::Unbounded;
      r.ray.clear();
      for (auto& v : step) r.ray.push_back(v.toDouble());
      return true;
    }
    for (size_t i = 0; i < n; ++i) x[i] += best * step[i];
    if (block < sides.size()) {
      W.push_back(block);
      std::sort(W.begin(), W.end());
    }
  }
  return false;
}

}  // namespace fg
