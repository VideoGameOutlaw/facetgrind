#include "qp/qp.hpp"

#include <algorithm>
#include <cmath>
#include <map>

#include "exact/exact_lp.hpp"
#include "lp/lp_solve.hpp"

namespace fg {

namespace {

// Symmetric Q of 1/2 x'Qx in minimisation form.
std::vector<std::map<int, Rational>> hessian(const Problem& p) {
  std::vector<std::map<int, Rational>> q(p.cols.size());
  Rational s(p.maximize ? -1 : 1);
  for (auto& t : p.quad) {
    if (t.i == t.j) {
      q[t.i][t.i] += s * t.v * Rational(2);
    } else {
      q[t.i][t.j] += s * t.v;
      q[t.j][t.i] += s * t.v;
    }
  }
  return q;
}

// Dense LU with partial pivoting and iterative refinement, for the augmented system.
class Dense {
 public:
  Dense(int n, std::vector<double> a) : n_(n), a_(std::move(a)), lu_(a_), perm_(static_cast<size_t>(n)) {
    for (int i = 0; i < n; ++i) perm_[i] = i;
    for (int k = 0; k < n; ++k) {
      int p = k;
      for (int i = k + 1; i < n; ++i)
        if (std::fabs(at(i, k)) > std::fabs(at(p, k))) p = i;
      if (p != k) {
        for (int j = 0; j < n; ++j) std::swap(at(p, j), at(k, j));
        std::swap(perm_[p], perm_[k]);
      }
      if (std::fabs(at(k, k)) < 1e-13) at(k, k) = 1e-13;
      for (int i = k + 1; i < n; ++i) {
        double f = at(i, k) /= at(k, k);
        if (f != 0)
          for (int j = k + 1; j < n; ++j) at(i, j) -= f * at(k, j);
      }
    }
  }
  std::vector<double> solve(const std::vector<double>& b) const {
    std::vector<double> x = raw(b);
    for (int pass = 0; pass < 3; ++pass) {
      std::vector<double> r = b;
      for (int i = 0; i < n_; ++i)
        for (int j = 0; j < n_; ++j) r[i] -= a_[static_cast<size_t>(i) * n_ + j] * x[j];
      std::vector<double> e = raw(r);
      for (int i = 0; i < n_; ++i) x[i] += e[i];
    }
    return x;
  }

 private:
  double& at(int i, int j) { return lu_[static_cast<size_t>(i) * n_ + j]; }
  double at(int i, int j) const { return lu_[static_cast<size_t>(i) * n_ + j]; }
  std::vector<double> raw(const std::vector<double>& b) const {
    std::vector<double> x(static_cast<size_t>(n_));
    for (int i = 0; i < n_; ++i) {
      double v = b[perm_[i]];
      for (int j = 0; j < i; ++j) v -= at(i, j) * x[j];
      x[i] = v;
    }
    for (int i = n_; i-- > 0;) {
      for (int j = i + 1; j < n_; ++j) x[i] -= at(i, j) * x[j];
      x[i] /= at(i, i);
    }
    return x;
  }
  int n_;
  std::vector<double> a_, lu_;
  std::vector<int> perm_;
};

// Solves the KKT system of the guessed active set in rationals and checks every condition.
bool exactPolish(const Problem& p, const std::vector<std::map<int, Rational>>& q, const LpData& d, QpResult& r) {
  int n = d.n, m = d.m;
  if (n + m > 160) return false;
  Rational s(p.maximize ? -1 : 1);
  std::vector<int> fixed(n, 0), act(m, 0);  // -1 at lower, 1 at upper
  std::vector<int> freeCols, actRows;
  for (int j = 0; j < n; ++j) {
    double gapL = r.x[j] - d.lo[j], gapU = d.hi[j] - r.x[j];
    if (d.lo[j] == d.hi[j] || (d.lo[j] > -kInf && r.d[j] > gapL)) fixed[j] = -1;
    else if (d.hi[j] < kInf && -r.d[j] > gapU) fixed[j] = 1;
    else freeCols.push_back(j);
  }
  std::vector<double> a(m, 0.0);
  for (int i = 0; i < m; ++i) {
    for (int k = d.rstart[i]; k < d.rstart[i + 1]; ++k) a[i] += d.rvalue[k] * r.x[d.rindex[k]];
    if (d.rlo[i] == d.rhi[i] || (d.rlo[i] > -kInf && r.y[i] > a[i] - d.rlo[i])) act[i] = -1;
    else if (d.rhi[i] < kInf && -r.y[i] > d.rhi[i] - a[i]) act[i] = 1;
    if (act[i]) actRows.push_back(i);
  }
  std::vector<Rational> x(n);
  for (int j = 0; j < n; ++j)
    if (fixed[j]) x[j] = fixed[j] < 0 ? *p.cols[j].lo : *p.cols[j].hi;
  std::vector<int> pos(n, -1);
  for (size_t k = 0; k < freeCols.size(); ++k) pos[freeCols[k]] = static_cast<int>(k);
  int nf = static_cast<int>(freeCols.size()), na = static_cast<int>(actRows.size()), N = nf + na;
  std::vector<std::map<int, Rational>> M(N);
  std::vector<Rational> rhs(N);
  for (int k = 0; k < nf; ++k) {
    int j = freeCols[k];
    rhs[k] = -(s * p.cols[j].cost);
    for (auto& [c, v] : q[j]) {
      if (pos[c] >= 0) M[k][pos[c]] = v;
      else rhs[k] -= v * x[c];
    }
  }
  for (int t = 0; t < na; ++t) {
    const Row& row = p.rows[actRows[t]];
    rhs[nf + t] = act[actRows[t]] < 0 ? *row.lo : *row.hi;
    for (auto& e : row.terms) {
      if (pos[e.col] >= 0) {
        M[nf + t][pos[e.col]] = e.v;
        M[pos[e.col]][nf + t] = -e.v;
      } else {
        rhs[nf + t] -= e.v * x[e.col];
      }
    }
  }
  std::vector<Rational> z;
  // Gaussian elimination that tolerates dependent (consistent) equations.
  std::vector<int> pivotCol;
  std::vector<int> rowsLeft(N);
  for (int i = 0; i < N; ++i) rowsLeft[i] = i;
  z.assign(N, Rational());
  std::vector<std::pair<int, int>> pivots;
  std::vector<char> used(N, 0);
  for (int step = 0; step < N; ++step) {
    int p1 = -1;
    size_t best = 1u << 30;
    for (int i = 0; i < N; ++i)
      if (!used[i] && !M[i].empty() && M[i].size() < best) {
        best = M[i].size();
        p1 = i;
      }
    if (p1 < 0) break;
    used[p1] = 1;
    int c = M[p1].begin()->first;
    Rational inv = M[p1].begin()->second.inverse();
    pivots.push_back({p1, c});
    for (int i = 0; i < N; ++i) {
      if (used[i]) continue;
      auto it = M[i].find(c);
      if (it == M[i].end()) continue;
      Rational f = it->second * inv;
      for (auto& [k, v] : M[p1]) {
        Rational& t = M[i][k];
        t -= f * v;
        if (t.isZero()) M[i].erase(k);
      }
      rhs[i] -= f * rhs[p1];
    }
  }
  for (int i = 0; i < N; ++i)
    if (!used[i] && !rhs[i].isZero()) return false;
  for (size_t k = pivots.size(); k-- > 0;) {
    auto [i, c] = pivots[k];
    Rational v = rhs[i];
    Rational diag;
    for (auto& [j, w] : M[i]) {
      if (j == c) diag = w;
      else v -= w * z[j];
    }
    z[c] = v / diag;
  }
  for (int k = 0; k < nf; ++k) x[freeCols[k]] = z[k];
  std::vector<Rational> y(m);
  for (int t = 0; t < na; ++t) y[actRows[t]] = z[nf + t];
  if (!p.violation(x).empty()) return false;
  // Signs of all multipliers.
  for (int i = 0; i < m; ++i) {
    if (y[i].sign() > 0 && !(p.rows[i].lo && act[i] && [&] {
          Rational v;
          for (auto& e : p.rows[i].terms) v += e.v * x[e.col];
          return v == *p.rows[i].lo;
        }())) return false;
    if (y[i].sign() < 0 && !(p.rows[i].hi && [&] {
          Rational v;
          for (auto& e : p.rows[i].terms) v += e.v * x[e.col];
          return v == *p.rows[i].hi;
        }())) return false;
  }
  std::vector<Rational> g(n);
  for (int j = 0; j < n; ++j) {
    g[j] = s * p.cols[j].cost;
    for (auto& [c, v] : q[j]) g[j] += v * x[c];
  }
  for (int i = 0; i < m; ++i)
    if (!y[i].isZero())
      for (auto& e : p.rows[i].terms) g[e.col] -= y[i] * e.v;
  for (int j = 0; j < n; ++j) {
    int sg = g[j].sign();
    if (sg > 0 && !(p.cols[j].lo && x[j] == *p.cols[j].lo)) return false;
    if (sg < 0 && !(p.cols[j].hi && x[j] == *p.cols[j].hi)) return false;
  }
  r.exact = true;
  r.objExact = p.objective(x);
  r.xExact = std::move(x);
  return true;
}

}  // namespace

bool isConvex(const Problem& p) {
  auto q = hessian(p);
  size_t n = q.size();
  // LDL' with diagonal pivots: a zero pivot needs a zero row, a negative one refutes convexity.
  for (size_t k = 0; k < n; ++k) {
    auto it = q[k].find(static_cast<int>(k));
    Rational d = it == q[k].end() ? Rational() : it->second;
    if (d.sign() < 0) return false;
    std::vector<std::pair<int, Rational>> row;
    for (auto& [j, v] : q[k])
      if (j > static_cast<int>(k) && !v.isZero()) row.push_back({j, v});
    if (d.isZero()) {
      if (!row.empty()) return false;
      continue;
    }
    for (auto& [i, vi] : row)
      for (auto& [j, vj] : row) q[i][j] -= vi * vj / d;
  }
  return true;
}

QpResult solveQp(const Problem& p) {
  QpResult r;
  if (!isConvex(p)) {
    r.status = QpResult::Status::NotConvex;
    return r;
  }
  auto hess = hessian(p);
  LpData d = LpData::from(p);
  int n = d.n, m = d.m;
  // Feasibility first.
  LpData feas = d;
  std::fill(feas.cost.begin(), feas.cost.end(), 0.0);
  LpResult fr = solveLp(feas);
  if (fr.status == Status::Infeasible) {
    r.status = QpResult::Status::Infeasible;
    r.farkas = fr.farkas;
    return r;
  }
  // Unbounded iff a recession direction with Qd = 0 improves the objective.
  {
    Problem rec;
    rec.maximize = p.maximize;
    for (auto& c : p.cols)
      rec.addCol(c.name, c.cost, c.lo ? Rational(0) : Rational(-1), c.hi ? Rational(0) : Rational(1), false);
    for (auto& row : p.rows)
      rec.addRow(row.name, row.lo ? Bound(Rational(0)) : std::nullopt, row.hi ? Bound(Rational(0)) : std::nullopt, row.terms);
    for (int j = 0; j < n; ++j) {
      std::vector<Term> t;
      for (auto& [k, v] : hess[j]) t.push_back({k, v});
      if (!t.empty()) rec.addRow("q" + std::to_string(j), Rational(0), Rational(0), std::move(t));
    }
    LpData rd = LpData::from(rec);
    LpResult rr = solveLp(rd);
    if (rr.status == Status::Optimal && rr.obj < -1e-7) {
      r.status = QpResult::Status::Unbounded;
      r.ray = rr.x;
      return r;
    }
  }
  // Variables: x, then one slack per row (its activity). Rows: A x - s = 0.
  int N = n + m;
  std::vector<double> lo = d.lo, hi = d.hi, c = d.cost;
  lo.insert(lo.end(), d.rlo.begin(), d.rlo.end());
  hi.insert(hi.end(), d.rhi.begin(), d.rhi.end());
  c.resize(N, 0.0);
  std::vector<double> Q(static_cast<size_t>(n) * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (auto& [j, v] : hess[i]) Q[static_cast<size_t>(i) * n + j] = v.toDouble();
  std::vector<double> x(N), y(m, 0.0), zl(N, 0.0), zu(N, 0.0);
  std::vector<char> hasL(N), hasU(N), fixed(N);
  for (int j = 0; j < N; ++j) {
    fixed[j] = lo[j] == hi[j];
    hasL[j] = lo[j] > -kInf && !fixed[j];
    hasU[j] = hi[j] < kInf && !fixed[j];
    if (fixed[j]) x[j] = lo[j];
    else if (hasL[j] && hasU[j]) x[j] = 0.5 * (lo[j] + hi[j]);
    else if (hasL[j]) x[j] = lo[j] + 1;
    else if (hasU[j]) x[j] = hi[j] - 1;
  }
  // Starting multipliers on the scale of the gradient keep the first steps long.
  {
    double big = 1;
    for (double v : c) big = std::max(big, std::fabs(v));
    for (double v : Q) big = std::max(big, std::fabs(v));
    for (int j = 0; j < N; ++j) {
      if (hasL[j]) zl[j] = big;
      if (hasU[j]) zu[j] = big;
    }
  }
  auto mulQ = [&](const std::vector<double>& v) {
    std::vector<double> o(n, 0.0);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j) o[i] += Q[static_cast<size_t>(i) * n + j] * v[j];
    return o;
  };
  double scale = 1;
  for (double v : c) scale = std::max(scale, std::fabs(v));
  double bestRes = 1e300;
  for (int it = 0; it < 200; ++it) {
    r.iterations = it;
    std::vector<double> qx = mulQ(x), rd(N), rp(m);
    for (int j = 0; j < N; ++j) rd[j] = (j < n ? qx[j] : 0) + c[j] - zl[j] + zu[j];
    for (int j = 0; j < n; ++j)
      for (int k = d.start[j]; k < d.start[j + 1]; ++k) rd[j] -= y[d.index[k]] * d.value[k];
    for (int i = 0; i < m; ++i) {
      rd[n + i] += y[i];
      rp[i] = -x[n + i];
      for (int k = d.rstart[i]; k < d.rstart[i + 1]; ++k) rp[i] += d.rvalue[k] * x[d.rindex[k]];
    }
    double mu = 0;
    int cnt = 0;
    for (int j = 0; j < N; ++j) {
      if (hasL[j]) mu += zl[j] * (x[j] - lo[j]), ++cnt;
      if (hasU[j]) mu += zu[j] * (hi[j] - x[j]), ++cnt;
    }
    if (cnt) mu /= cnt;
    double pr = 0, dr = 0;
    for (double v : rp) pr = std::max(pr, std::fabs(v));
    for (int j = 0; j < N; ++j)
      if (!fixed[j]) dr = std::max(dr, std::fabs(rd[j]) / scale);
    r.kktResidual = std::max({pr, dr, mu / scale});
    bestRes = std::min(bestRes, r.kktResidual);
    if (r.kktResidual < 1e-9) break;
    // Augmented system in (dx, -dy): [Q + D, A'; A, -1/Ds]. Fixed variables keep their value.
    std::vector<double> D(N, 1e-12);
    for (int j = 0; j < N; ++j) {
      if (hasL[j]) D[j] += zl[j] / (x[j] - lo[j]);
      if (hasU[j]) D[j] += zu[j] / (hi[j] - x[j]);
    }
    std::vector<double> K(static_cast<size_t>(N) * N, 0.0);
    auto k = [&](int i, int j) -> double& { return K[static_cast<size_t>(i) * N + j]; };
    for (int i = 0; i < n; ++i) {
      if (fixed[i]) {
        k(i, i) = 1;
        continue;
      }
      for (int j = 0; j < n; ++j)
        if (!fixed[j]) k(i, j) = Q[static_cast<size_t>(i) * n + j];
      k(i, i) += D[i];
    }
    for (int i = 0; i < m; ++i) {
      for (int t = d.rstart[i]; t < d.rstart[i + 1]; ++t) {
        int j = d.rindex[t];
        if (fixed[j]) continue;
        k(n + i, j) = d.rvalue[t];
        k(j, n + i) = d.rvalue[t];
      }
      k(n + i, n + i) = fixed[n + i] ? -1e-13 : -1 / D[n + i];
    }
    Dense lu(N, std::move(K));
    std::vector<double> dx(N), dy(m), dzl(N), dzu(N);
    auto step = [&](const std::vector<double>& cl, const std::vector<double>& cu) {
      // H dx - A' dy = g, A dx - ds = -rp
      std::vector<double> g(N);
      for (int j = 0; j < N; ++j) {
        g[j] = -rd[j];
        if (hasL[j]) g[j] += cl[j] / (x[j] - lo[j]);
        if (hasU[j]) g[j] -= cu[j] / (hi[j] - x[j]);
        if (fixed[j]) g[j] = 0;
      }
      std::vector<double> rhs(g.begin(), g.begin() + n);
      for (int i = 0; i < m; ++i) rhs.push_back(-rp[i] + (fixed[n + i] ? 0 : g[n + i] / D[n + i]));
      std::vector<double> sol = lu.solve(rhs);
      for (int j = 0; j < n; ++j) dx[j] = sol[j];
      for (int i = 0; i < m; ++i) {
        dy[i] = -sol[n + i];
        dx[n + i] = fixed[n + i] ? 0 : (g[n + i] - dy[i]) / D[n + i];
      }
      for (int j = 0; j < N; ++j) {
        if (fixed[j]) dx[j] = 0;
        dzl[j] = hasL[j] ? (cl[j] - zl[j] * dx[j]) / (x[j] - lo[j]) : 0;
        dzu[j] = hasU[j] ? (cu[j] + zu[j] * dx[j]) / (hi[j] - x[j]) : 0;
      }
    };
    auto length = [&](bool primal) {
      double a = 1;
      for (int j = 0; j < N; ++j) {
        if (primal) {
          if (hasL[j] && dx[j] < 0) a = std::min(a, -(x[j] - lo[j]) / dx[j]);
          if (hasU[j] && dx[j] > 0) a = std::min(a, (hi[j] - x[j]) / dx[j]);
        } else {
          if (hasL[j] && dzl[j] < 0) a = std::min(a, -zl[j] / dzl[j]);
          if (hasU[j] && dzu[j] < 0) a = std::min(a, -zu[j] / dzu[j]);
        }
      }
      return a;
    };
    std::vector<double> cl(N, 0.0), cu(N, 0.0);
    for (int j = 0; j < N; ++j) {
      if (hasL[j]) cl[j] = -zl[j] * (x[j] - lo[j]);
      if (hasU[j]) cu[j] = -zu[j] * (hi[j] - x[j]);
    }
    step(cl, cu);
    double ap = length(true), ad = length(false), after = 0;
    for (int j = 0; j < N; ++j) {
      if (hasL[j]) after += (zl[j] + ad * dzl[j]) * (x[j] + ap * dx[j] - lo[j]);
      if (hasU[j]) after += (zu[j] + ad * dzu[j]) * (hi[j] - x[j] - ap * dx[j]);
    }
    double sigma = cnt && mu > 0 ? std::pow(std::max(0.0, after / cnt) / mu, 3) : 0;
    for (int j = 0; j < N; ++j) {
      if (hasL[j]) cl[j] += sigma * mu - dx[j] * dzl[j];
      if (hasU[j]) cu[j] += sigma * mu + dx[j] * dzu[j];
    }
    step(cl, cu);
    // One common step length: primal and dual are coupled through Q.
    double a = std::min(1.0, 0.995 * std::min(length(true), length(false)));
    if (cnt == 0) a = 1;
    for (int j = 0; j < N; ++j) {
      x[j] += a * dx[j];
      zl[j] += a * dzl[j];
      zu[j] += a * dzu[j];
    }
    for (int i = 0; i < m; ++i) y[i] += a * dy[i];
    if (!(a > 1e-14)) break;
  }
  r.status = r.kktResidual < 1e-6 ? QpResult::Status::Optimal : QpResult::Status::Failed;
  r.x.assign(x.begin(), x.begin() + n);
  r.y = y;
  r.d.assign(n, 0.0);
  std::vector<double> qx = mulQ(x);
  double obj = d.offset;
  for (int j = 0; j < n; ++j) {
    r.d[j] = qx[j] + c[j];
    for (int k = d.start[j]; k < d.start[j + 1]; ++k) r.d[j] -= y[d.index[k]] * d.value[k];
    obj += c[j] * x[j] + 0.5 * x[j] * qx[j];
  }
  r.obj = p.maximize ? -obj : obj;
  if (r.status != QpResult::Status::Optimal || !exactPolish(p, hess, d, r)) activeSetQp(p, r);
  return r;
}

}  // namespace fg
