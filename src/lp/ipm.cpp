#include "lp/ipm.hpp"

#include <algorithm>
#include <cmath>

#include "lp/cholesky.hpp"

namespace fg {

namespace {

// min c'x, A x = b, x >= 0, with the recipe for mapping back.
struct Standard {
  SparseCols a;
  std::vector<double> b, c;
  struct Map {
    int pos = -1, neg = -1;  // x = base + x[pos] - x[neg]
    double base = 0;
  };
  std::vector<Map> cols;
  int rows = 0;
};

Standard convert(const LpData& d) {
  Standard s;
  std::vector<double> rhs(d.m, 0.0);
  std::vector<std::vector<std::pair<int, double>>> col;
  std::vector<double> cost;
  auto add = [&](std::vector<std::pair<int, double>> entries, double c) {
    col.push_back(std::move(entries));
    cost.push_back(c);
    return static_cast<int>(col.size()) - 1;
  };
  std::vector<std::pair<int, double>> boxed;  // standard column, upper bound
  s.cols.resize(d.n);
  std::vector<double> shift(d.m, 0.0);
  for (int j = 0; j < d.n; ++j) {
    std::vector<std::pair<int, double>> e, ne;
    for (int k = d.start[j]; k < d.start[j + 1]; ++k) {
      e.push_back({d.index[k], d.value[k]});
      ne.push_back({d.index[k], -d.value[k]});
    }
    auto& map = s.cols[j];
    bool lo = d.lo[j] > -kInf, hi = d.hi[j] < kInf;
    if (lo) {
      map.base = d.lo[j];
      map.pos = add(e, d.cost[j]);
      if (hi) boxed.push_back({map.pos, d.hi[j] - d.lo[j]});
    } else if (hi) {
      map.base = d.hi[j];
      map.neg = add(ne, -d.cost[j]);
    } else {
      map.pos = add(e, d.cost[j]);
      map.neg = add(ne, -d.cost[j]);
    }
    if (map.base != 0)
      for (auto [i, v] : e) shift[i] += v * map.base;
  }
  for (int i = 0; i < d.m; ++i) {
    bool lo = d.rlo[i] > -kInf, hi = d.rhi[i] < kInf;
    if (lo && hi && d.rlo[i] == d.rhi[i]) {
      rhs[i] = d.rlo[i] - shift[i];
    } else if (lo) {
      rhs[i] = d.rlo[i] - shift[i];
      int k = add({{i, -1.0}}, 0);
      if (hi) boxed.push_back({k, d.rhi[i] - d.rlo[i]});
    } else if (hi) {
      rhs[i] = d.rhi[i] - shift[i];
      add({{i, 1.0}}, 0);
    } else {
      rhs[i] = -shift[i];
      add({{i, 1.0}}, 0);
      add({{i, -1.0}}, 0);
    }
  }
  s.rows = d.m;
  for (auto [k, u] : boxed) {
    int r = static_cast<int>(rhs.size());
    rhs.push_back(u);
    col[k].push_back({r, 1.0});
    add({{r, 1.0}}, 0);
  }
  s.a.m = static_cast<int>(rhs.size());
  s.a.n = static_cast<int>(col.size());
  for (auto& c : col) {
    for (auto [i, v] : c) {
      s.a.index.push_back(i);
      s.a.value.push_back(v);
    }
    s.a.start.push_back(static_cast<int>(s.a.index.size()));
  }
  s.b = std::move(rhs);
  s.c = std::move(cost);
  return s;
}

double dot(const std::vector<double>& a, const std::vector<double>& b) {
  double s = 0;
  for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}
double norm(const std::vector<double>& a) {
  double s = 0;
  for (double v : a) s = std::max(s, std::fabs(v));
  return s;
}

}  // namespace

LpResult solveIpm(const LpData& d, IpmInfo* info, double tol) {
  Standard st = convert(d);
  const SparseCols& A = st.a;
  int m = A.m, n = A.n;
  auto mulA = [&](const std::vector<double>& x) {
    std::vector<double> r(m, 0.0);
    for (int j = 0; j < n; ++j)
      if (x[j] != 0)
        for (int k = A.start[j]; k < A.start[j + 1]; ++k) r[A.index[k]] += A.value[k] * x[j];
    return r;
  };
  auto mulAt = [&](const std::vector<double>& y) {
    std::vector<double> r(n, 0.0);
    for (int j = 0; j < n; ++j) {
      double s = 0;
      for (int k = A.start[j]; k < A.start[j + 1]; ++k) s += A.value[k] * y[A.index[k]];
      r[j] = s;
    }
    return r;
  };
  NormalSolver chol;
  chol.analyse(A);
  std::vector<double> x(n, 1.0), s(n, 1.0), y(m, 0.0), D(n);
  double tau = 1, kappa = 1;
  LpResult res;
  double bn = 1 + norm(st.b), cn = 1 + norm(st.c);

  // Solves [-D^-1 A'; A 0][u; v] = [r1; r2] with refinement on the normal equations.
  auto solveKkt = [&](const std::vector<double>& r1, const std::vector<double>& r2, std::vector<double>& u,
                      std::vector<double>& v) {
    std::vector<double> t(n);
    for (int j = 0; j < n; ++j) t[j] = D[j] * r1[j];
    std::vector<double> rhs = mulA(t);
    for (int i = 0; i < m; ++i) rhs[i] += r2[i];
    v = rhs;
    chol.solve(v);
    for (int pass = 0; pass < 3; ++pass) {
      std::vector<double> z = mulAt(v);
      for (int j = 0; j < n; ++j) z[j] *= D[j];
      std::vector<double> az = mulA(z);
      for (int i = 0; i < m; ++i) az[i] = rhs[i] - az[i];
      if (norm(az) <= 1e-13 * (1 + norm(rhs))) break;
      chol.solve(az);
      for (int i = 0; i < m; ++i) v[i] += az[i];
    }
    u = mulAt(v);
    for (int j = 0; j < n; ++j) u[j] = D[j] * (u[j] - r1[j]);
  };

  auto finish = [&](Status status) {
    res.status = status;
    double t = status == Status::Optimal ? tau : 1;
    res.x.assign(d.n, 0.0);
    for (int j = 0; j < d.n; ++j) {
      auto& mp = st.cols[j];
      double v = (mp.pos >= 0 ? x[mp.pos] : 0) - (mp.neg >= 0 ? x[mp.neg] : 0);
      res.x[j] = v / t;
      if (status == Status::Optimal) res.x[j] = std::clamp(res.x[j] + mp.base, d.lo[j], d.hi[j]);
    }
    res.y.assign(y.begin(), y.begin() + d.m);
    for (double& v : res.y) v /= t;
    if (status == Status::Infeasible) res.farkas = res.y;
    if (status == Status::Unbounded) res.ray = res.x;
    res.activity.assign(d.m, 0.0);
    for (int i = 0; i < d.m; ++i)
      for (int k = d.rstart[i]; k < d.rstart[i + 1]; ++k) res.activity[i] += d.rvalue[k] * res.x[d.rindex[k]];
    res.d.assign(d.n, 0.0);
    res.obj = d.offset;
    for (int j = 0; j < d.n; ++j) {
      double v = d.cost[j];
      for (int k = d.start[j]; k < d.start[j + 1]; ++k) v -= res.y[d.index[k]] * d.value[k];
      res.d[j] = v;
      res.obj += d.cost[j] * res.x[j];
    }
    if (info) info->factorNonzeros = chol.factorNonzeros();
    return res;
  };

  double bestMerit = 1e300;
  int noProgress = 0;
  for (int it = 0; it < 200; ++it) {
    std::vector<double> ax = mulA(x), aty = mulAt(y);
    std::vector<double> rp(m), rd(n);
    for (int i = 0; i < m; ++i) rp[i] = st.b[i] * tau - ax[i];
    for (int j = 0; j < n; ++j) rd[j] = st.c[j] * tau - aty[j] - s[j];
    double cx = dot(st.c, x), by = dot(st.b, y);
    double rg = kappa + cx - by;
    double mu = (dot(x, s) + tau * kappa) / (n + 1);
    double pr = norm(rp) / (tau * bn), dr = norm(rd) / (tau * cn);
    double gap = std::fabs(cx - by) / (tau + std::fabs(by));
    if (info) *info = {it, 0, pr, dr, gap};
    res.iterations = it;
    if (pr < tol && dr < tol && gap < tol) return finish(Status::Optimal);
    // Certificates: y with A'y + s = 0, b'y > 0, or x with A x = 0, c'x < 0.
    if (tau < 1e-3 * std::max(1.0, kappa) || mu < 1e-12) {
      if (by > 0) {
        double worst = 0;
        for (int j = 0; j < n; ++j) worst = std::max(worst, aty[j]);
        if (worst <= 1e-9 * by) return finish(Status::Infeasible);
      }
      if (cx < 0 && norm(ax) <= 1e-9 * -cx) return finish(Status::Unbounded);
    }
    double merit = std::max({pr, dr, gap});
    if (merit < 0.9 * bestMerit) {
      bestMerit = merit;
      noProgress = 0;
    } else if (++noProgress > 40) {
      break;
    }
    for (int j = 0; j < n; ++j) D[j] = std::clamp(x[j] / s[j], 1e-30, 1e30);
    chol.factor(D);
    std::vector<double> p, q, u, v;
    solveKkt(st.c, st.b, p, q);
    double denom = -dot(st.c, p) + dot(st.b, q) + kappa / tau;

    std::vector<double> dx(n), dy(m), ds(n);
    double dtau = 0, dkappa = 0;
    auto direction = [&](double eta, const std::vector<double>& rxs, double rtk) {
      std::vector<double> r1(n), r2(m);
      for (int j = 0; j < n; ++j) r1[j] = eta * rd[j] - rxs[j] / x[j];
      for (int i = 0; i < m; ++i) r2[i] = eta * rp[i];
      solveKkt(r1, r2, u, v);
      dtau = (eta * rg + dot(st.c, u) - dot(st.b, v) + rtk / tau) / denom;
      for (int j = 0; j < n; ++j) {
        dx[j] = u[j] + p[j] * dtau;
        ds[j] = (rxs[j] - s[j] * dx[j]) / x[j];
      }
      for (int i = 0; i < m; ++i) dy[i] = v[i] + q[i] * dtau;
      dkappa = (rtk - kappa * dtau) / tau;
    };
    auto maxStep = [&]() {
      double a = 1e30;
      for (int j = 0; j < n; ++j) {
        if (dx[j] < 0) a = std::min(a, -x[j] / dx[j]);
        if (ds[j] < 0) a = std::min(a, -s[j] / ds[j]);
      }
      if (dtau < 0) a = std::min(a, -tau / dtau);
      if (dkappa < 0) a = std::min(a, -kappa / dkappa);
      return a;
    };
    std::vector<double> rxs(n);
    for (int j = 0; j < n; ++j) rxs[j] = -x[j] * s[j];
    direction(1, rxs, -tau * kappa);
    double aff = std::min(1.0, maxStep());
    double gamma = (1 - aff) * (1 - aff) * std::min(0.5, 1 - aff);
    for (int j = 0; j < n; ++j) rxs[j] = gamma * mu - x[j] * s[j] - dx[j] * ds[j];
    direction(1 - gamma, rxs, gamma * mu - tau * kappa - dtau * dkappa);
    double step = maxStep();
    if (!(step > 1e-12)) break;
    step = std::min(1.0, 0.9995 * step);
    for (int j = 0; j < n; ++j) {
      x[j] += step * dx[j];
      s[j] += step * ds[j];
    }
    for (int i = 0; i < m; ++i) y[i] += step * dy[i];
    tau += step * dtau;
    kappa += step * dkappa;
    // The model is homogeneous: keep it at a sane scale.
    double scale = std::max(tau, kappa);
    if (scale < 1e-6 || scale > 1e6) {
      for (double& t : x) t /= scale;
      for (double& t : s) t /= scale;
      for (double& t : y) t /= scale;
      tau /= scale;
      kappa /= scale;
    }
    if (!std::isfinite(tau) || !std::isfinite(kappa)) break;
  }
  return finish(bestMerit < 1e-5 ? Status::Optimal : Status::Failed);
}

}  // namespace fg
