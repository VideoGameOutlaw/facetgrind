#include "lp/lp_solve.hpp"

#include <algorithm>
#include <cmath>

#include "lp/presolve.hpp"

namespace fg {

namespace {

struct Scaling {
  std::vector<double> row, col;
  LpData data;
};

double pow2(double v) { return std::ldexp(1.0, static_cast<int>(std::lround(std::log2(v)))); }

// Geometric scaling followed by equilibration, rounded to powers of two so nothing is rounded.
Scaling scaleProblem(const LpData& d) {
  Scaling s;
  s.row.assign(d.m, 1);
  s.col.assign(d.n, 1);
  double mn = 1e300, mx = 0;
  for (double v : d.value) {
    mn = std::min(mn, std::fabs(v));
    mx = std::max(mx, std::fabs(v));
  }
  bool needed = mx > 0 && (mn < 0.2 || mx > 5);
  if (needed) {
    for (int pass = 0; pass < 4; ++pass) {
      for (int i = 0; i < d.m; ++i) {
        double a = 1e300, b = 0;
        for (int k = d.rstart[i]; k < d.rstart[i + 1]; ++k) {
          double v = std::fabs(d.rvalue[k]) * s.col[d.rindex[k]];
          a = std::min(a, v);
          b = std::max(b, v);
        }
        if (b > 0) s.row[i] = 1 / std::sqrt(a * b);
      }
      for (int j = 0; j < d.n; ++j) {
        double a = 1e300, b = 0;
        for (int k = d.start[j]; k < d.start[j + 1]; ++k) {
          double v = std::fabs(d.value[k]) * s.row[d.index[k]];
          a = std::min(a, v);
          b = std::max(b, v);
        }
        if (b > 0) s.col[j] = 1 / std::sqrt(a * b);
      }
    }
    for (int j = 0; j < d.n; ++j) {
      double b = 0;
      for (int k = d.start[j]; k < d.start[j + 1]; ++k) b = std::max(b, std::fabs(d.value[k]) * s.row[d.index[k]]);
      if (b > 0) s.col[j] = 1 / b;
    }
    for (double& v : s.row) v = pow2(std::clamp(v, 1e-10, 1e10));
    for (double& v : s.col) v = pow2(std::clamp(v, 1e-10, 1e10));
  }
  s.data = d;
  auto div = [](double b, double f) { return std::fabs(b) >= kInf ? b : b / f; };
  for (int j = 0; j < d.n; ++j) {
    s.data.cost[j] *= s.col[j];
    s.data.lo[j] = div(d.lo[j], s.col[j]);
    s.data.hi[j] = div(d.hi[j], s.col[j]);
    for (int k = d.start[j]; k < d.start[j + 1]; ++k) s.data.value[k] *= s.col[j] * s.row[d.index[k]];
  }
  for (int i = 0; i < d.m; ++i) {
    s.data.rlo[i] = div(d.rlo[i], 1 / s.row[i]);
    s.data.rhi[i] = div(d.rhi[i], 1 / s.row[i]);
  }
  s.data.buildRows();
  return s;
}

void unscale(const Scaling& s, LpResult& r) {
  for (size_t j = 0; j < s.col.size(); ++j) {
    r.x[j] *= s.col[j];
    r.d[j] /= s.col[j];
    if (!r.ray.empty()) r.ray[j] *= s.col[j];
  }
  for (size_t i = 0; i < s.row.size(); ++i) {
    r.activity[i] /= s.row[i];
    r.y[i] *= s.row[i];
    if (!r.farkas.empty()) r.farkas[i] *= s.row[i];
  }
}

LpResult runMethod(const LpData& d, const LpOptions& o, LpStats* stats) {
  if (d.m == 0) {  // separable
    LpResult r;
    r.status = Status::Optimal;
    r.obj = d.offset;
    r.d = d.cost;
    for (int j = 0; j < d.n; ++j) {
      if (d.lo[j] > d.hi[j]) r.status = Status::Infeasible;
      double v = d.cost[j] > 0 ? d.lo[j] : d.cost[j] < 0 ? d.hi[j] : (d.lo[j] > -kInf ? d.lo[j] : std::min(d.hi[j], 0.0));
      r.basis.at.push_back(v <= -kInf || v >= kInf ? At::Free : v == d.lo[j] ? At::Lower : v == d.hi[j] ? At::Upper : At::Free);
      if (std::fabs(v) >= kInf) {
        if (r.status == Status::Optimal) r.status = Status::Unbounded;
        r.ray.assign(d.n, 0.0);
        r.ray[j] = v > 0 ? 1 : -1;
        v = 0;
      }
      r.x.push_back(v);
      r.obj += v * d.cost[j];
    }
    if (r.status != Status::Unbounded) r.ray.clear();
    return r;
  }
  Scaling s = scaleProblem(d);
  if (!o.scale) {
    s.row.assign(d.m, 1);
    s.col.assign(d.n, 1);
    s.data = d;
  }
  LpResult r;
  if (o.method == Method::Barrier) {
    IpmInfo info;
    r = solveIpm(s.data, &info);
    if (stats) {
      stats->ipm = info;
      stats->mainIterations = info.iterations;
    }
    if (r.status == Status::Failed || o.crossover) {
      Simplex sx;
      sx.load(s.data);
      Status st;
      if (r.status == Status::Optimal) {
        auto cut = r;
        st = sx.pushFrom(cut.x, cut.activity, o.simplex);
      } else {
        st = sx.solve(o.simplex);
      }
      if (st == Status::Failed) {
        sx.slackBasis();
        st = sx.solve(o.simplex);
      }
      if (stats) stats->cleanupIterations = sx.iterations();
      r = sx.result(st);
    }
    unscale(s, r);
    return r;
  }
  Simplex sx;
  sx.load(s.data);
  if (o.start && !o.start->empty()) sx.setBasis(*o.start);
  Status st = o.method == Method::Primal ? sx.primal(o.simplex) : sx.solve(o.simplex);
  if (st == Status::Failed) {
    SimplexOptions q = o.simplex;
    sx.slackBasis();
    st = o.method == Method::Primal ? sx.solve(q) : sx.primal(q);
  }
  if (stats) stats->mainIterations = sx.iterations();
  r = sx.result(st);
  unscale(s, r);
  return r;
}

}  // namespace

LpResult solveLp(const LpData& d, const LpOptions& o, LpStats* stats) {
  bool crossed = false;
  for (int j = 0; j < d.n; ++j) crossed = crossed || d.lo[j] > d.hi[j];
  for (int i = 0; i < d.m; ++i) crossed = crossed || d.rlo[i] > d.rhi[i];
  if (crossed) {  // a single variable or row is contradictory; no multipliers are needed
    LpResult r;
    r.status = Status::Infeasible;
    r.x.assign(d.n, 0.0);
    r.d = r.x;
    r.activity.assign(d.m, 0.0);
    r.y = r.farkas = r.activity;
    r.basis.at.assign(d.n, At::Lower);
    r.basis.at.insert(r.basis.at.end(), d.m, At::Basic);
    return r;
  }
  if (o.presolve && !(o.start && !o.start->empty())) {
    Presolve p;
    if (p.run(d) == Presolve::Outcome::Reduced && (p.removedRows() > 0 || p.removedCols() > 0)) {
      if (stats) {
        stats->removedRows = p.removedRows();
        stats->removedCols = p.removedCols();
      }
      LpResult r = runMethod(p.reduced(), o, stats);
      if (r.status == Status::Optimal) {
        p.postsolve(r);
        if (o.method == Method::Barrier && !o.crossover) return r;
        // A basis of the original problem, by crossover from the restored point.
        Scaling s = scaleProblem(d);
        Simplex sx;
        sx.load(s.data);
        std::vector<double> x = r.x, a = r.activity;
        for (int j = 0; j < d.n; ++j) x[j] /= s.col[j];
        for (int i = 0; i < d.m; ++i) a[i] *= s.row[i];
        Status st = sx.pushFrom(x, a, o.simplex);
        if (stats) stats->cleanupIterations += sx.iterations();
        if (st == Status::Optimal) {
          long it = r.iterations;
          r = sx.result(st);
          r.iterations += it;
          unscale(s, r);
          return r;
        }
      }
      // Certificates are wanted for the original rows: solve it directly.
    }
  }
  return runMethod(d, o, stats);
}

double Residuals::worst() const { return std::max({primal, dual, complementarity, gap}); }

Residuals kkt(const LpData& d, const LpResult& r) {
  Residuals q;
  auto below = [](double v, double b) { return b <= -kInf ? 0 : std::max(0.0, b - v) / (1 + std::fabs(b)); };
  auto above = [](double v, double b) { return b >= kInf ? 0 : std::max(0.0, v - b) / (1 + std::fabs(b)); };
  double cn = 1;
  for (double c : d.cost) cn = std::max(cn, std::fabs(c));
  double dualObj = d.offset, obj = d.offset;
  auto side = [&](double rc, double v, double lo, double hi) {
    q.primal = std::max({q.primal, below(v, lo), above(v, hi)});
    double b = rc > 0 ? lo : hi;
    if (std::fabs(b) >= kInf) {
      q.dual = std::max(q.dual, std::fabs(rc) / cn);
    } else {
      dualObj += rc * b;
      q.complementarity = std::max(q.complementarity, std::min(std::fabs(rc) / cn, std::fabs(v - b) / (1 + std::fabs(b))));
    }
  };
  for (int j = 0; j < d.n; ++j) {
    double rc = d.cost[j];
    for (int k = d.start[j]; k < d.start[j + 1]; ++k) rc -= r.y[d.index[k]] * d.value[k];
    side(rc, r.x[j], d.lo[j], d.hi[j]);
    obj += d.cost[j] * r.x[j];
  }
  for (int i = 0; i < d.m; ++i) {
    double a = 0;
    for (int k = d.rstart[i]; k < d.rstart[i + 1]; ++k) a += d.rvalue[k] * r.x[d.rindex[k]];
    side(r.y[i], a, d.rlo[i], d.rhi[i]);
  }
  q.gap = std::fabs(obj - dualObj) / (1 + std::fabs(obj));
  return q;
}

double farkasMargin(const LpData& d, const std::vector<double>& y0) {
  if (static_cast<int>(y0.size()) != d.m) return -1;
  std::vector<double> y = y0;
  double scale = 0;
  for (double v : y) scale = std::max(scale, std::fabs(v));
  if (scale == 0) {
    for (int j = 0; j < d.n; ++j)
      if (d.lo[j] > d.hi[j]) return d.lo[j] - d.hi[j];
    for (int i = 0; i < d.m; ++i)
      if (d.rlo[i] > d.rhi[i]) return d.rlo[i] - d.rhi[i];
    return -1;
  }
  double sup = 0;
  auto add = [&](double c, double lo, double hi) {
    double b = c > 0 ? hi : lo;
    if (std::fabs(b) >= kInf) {
      if (std::fabs(c) > 1e-7) sup = 1e300;
      return;
    }
    if (c != 0) sup += c * b;
  };
  for (int i = 0; i < d.m; ++i) add(-y[i] / scale, d.rlo[i], d.rhi[i]);
  for (int j = 0; j < d.n; ++j) {
    double c = 0;
    for (int k = d.start[j]; k < d.start[j + 1]; ++k) c += y[d.index[k]] / scale * d.value[k];
    add(c, d.lo[j], d.hi[j]);
  }
  return -sup;
}

double rayMargin(const LpData& d, const std::vector<double>& ray) {
  if (static_cast<int>(ray.size()) != d.n) return -1;
  double scale = 0, c = 0, bad = 0;
  for (double v : ray) scale = std::max(scale, std::fabs(v));
  if (scale == 0) return -1;
  auto check = [&](double v, double lo, double hi) {
    if (lo > -kInf) bad = std::max(bad, -v);
    if (hi < kInf) bad = std::max(bad, v);
  };
  for (int j = 0; j < d.n; ++j) {
    c += d.cost[j] * ray[j] / scale;
    check(ray[j] / scale, d.lo[j], d.hi[j]);
  }
  for (int i = 0; i < d.m; ++i) {
    double a = 0;
    for (int k = d.rstart[i]; k < d.rstart[i + 1]; ++k) a += d.rvalue[k] * ray[d.rindex[k]] / scale;
    check(a, d.rlo[i], d.rhi[i]);
  }
  return bad > 1e-7 ? -bad : -c;
}

Ranging rangeAnalysis(const LpData& d, const LpResult& r) {
  Ranging out;
  Simplex sx;
  sx.load(d);
  sx.setBasis(r.basis);
  SimplexOptions o;
  o.perturb = false;
  sx.primal(o);
  const auto& head = sx.heads();
  const auto& dj = sx.reducedCosts();
  const auto& x = sx.values();
  std::vector<At> at = sx.basis().at;
  int N = d.n + d.m;
  double sign = d.negated ? -1 : 1;
  std::vector<int> slot(N, -1);
  for (int s = 0; s < d.m; ++s) slot[head[s]] = s;
  auto user = [&](double lo, double hi) {
    if (sign < 0) return Range{-hi, -lo};
    return Range{lo, hi};
  };
  std::vector<double> rho, col;
  for (int j = 0; j < d.n; ++j) {
    double lo = -kInf, hi = kInf;
    if (at[j] != At::Basic) {
      if (d.lo[j] == d.hi[j]) {
      } else if (at[j] == At::Lower) {
        lo = d.cost[j] - dj[j];
      } else if (at[j] == At::Upper) {
        hi = d.cost[j] - dj[j];
      } else {
        lo = hi = d.cost[j];
      }
    } else {
      // d_k changes by -t * alpha_k when the cost of basic j changes by t.
      sx.tableauRow(slot[j], rho);
      double up = kInf, down = kInf;
      for (int k = 0; k < N; ++k) {
        if (at[k] == At::Basic) continue;
        double klo = k < d.n ? d.lo[k] : d.rlo[k - d.n], khi = k < d.n ? d.hi[k] : d.rhi[k - d.n];
        if (klo == khi) continue;
        double a = 0;
        if (k >= d.n) a = -rho[k - d.n];
        else
          for (int q = d.start[k]; q < d.start[k + 1]; ++q) a += rho[d.index[q]] * d.value[q];
        if (std::fabs(a) < 1e-9) continue;
        double room = std::fabs(dj[k]) / std::fabs(a);
        bool hurtsUp = at[k] == At::Free || (at[k] == At::Lower ? a > 0 : a < 0);
        bool hurtsDown = at[k] == At::Free || !hurtsUp;
        if (hurtsUp) up = std::min(up, room);
        if (hurtsDown) down = std::min(down, room);
      }
      lo = down >= kInf ? -kInf : d.cost[j] - down;
      hi = up >= kInf ? kInf : d.cost[j] + up;
    }
    out.cost.push_back(user(lo, hi));
  }
  for (int i = 0; i < d.m; ++i) {
    int j = d.n + i;
    if (at[j] == At::Basic) {
      // Slack row: its one finite side may move until it touches the activity.
      bool lo = d.rlo[i] > -kInf, hi = d.rhi[i] < kInf;
      out.rhs.push_back(lo && hi ? Range{-kInf, kInf} : lo ? Range{-kInf, x[j]} : hi ? Range{x[j], kInf} : Range{-kInf, kInf});
      continue;
    }
    sx.column(j, col);  // x_B changes by -t col
    double up = kInf, down = kInf;
    for (int s = 0; s < d.m; ++s) {
      int k = head[s];
      double a = col[s];
      if (std::fabs(a) < 1e-9) continue;
      double roomLo = sx.lower(k) > -kInf ? std::max(0.0, x[k] - sx.lower(k)) : kInf;
      double roomHi = sx.upper(k) < kInf ? std::max(0.0, sx.upper(k) - x[k]) : kInf;
      if (a > 0) {
        if (roomLo < kInf) up = std::min(up, roomLo / a);
        if (roomHi < kInf) down = std::min(down, roomHi / a);
      } else {
        if (roomHi < kInf) up = std::min(up, roomHi / -a);
        if (roomLo < kInf) down = std::min(down, roomLo / -a);
      }
    }
    out.rhs.push_back({down >= kInf ? -kInf : x[j] - down, up >= kInf ? kInf : x[j] + up});
  }
  return out;
}

}  // namespace fg
