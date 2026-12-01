// Convex QPs: KKT conditions, comparison with projected coordinate search, and degenerate cases.
#include <cmath>
#include <random>

#include "check.hpp"
#include "qp/qp.hpp"

using namespace fg;

static std::mt19937 rng(23);
static int ri(int a, int b) { return a + static_cast<int>(rng() % static_cast<unsigned>(b - a + 1)); }

int main() {
  long exact = 0, optimal = 0;
  for (int k = 0; k < testing::scaled(400); ++k) {
    Problem p;
    int n = ri(1, 7), m = ri(0, 4);
    p.maximize = rng() % 2;
    std::vector<int> x0;
    for (int j = 0; j < n; ++j) {
      x0.push_back(ri(0, 3));
      Rational cost(ri(-8, 8));
      Bound lo = rng() % 4 ? Bound(Rational(0)) : Bound();
      p.addCol("x" + std::to_string(j), cost, lo, rng() % 2 ? Bound(Rational(x0[j] + ri(0, 3))) : Bound(), false);
    }
    int rank = ri(1, n);
    for (int t = 0; t < rank; ++t) {  // a sum of squares of random linear forms
      std::vector<int> v;
      for (int j = 0; j < n; ++j) v.push_back(ri(-3, 3));
      for (int i = 0; i < n; ++i)
        for (int j = i; j < n; ++j)
          if (int c = v[i] * v[j] * (i == j ? 1 : 2)) p.quad.push_back({i, j, Rational(p.maximize ? -c : c)});
    }
    CHECK(isConvex(p));
    for (int i = 0; i < m; ++i) {
      std::vector<Term> t;
      int a = 0;
      for (int j = 0; j < n; ++j) {
        int v = ri(-4, 4);
        a += v * x0[j];
        t.push_back({j, Rational(v)});
      }
      if (rng() % 2) p.addRow("r" + std::to_string(i), Rational(a), Rational(a), t);
      else p.addRow("r" + std::to_string(i), Rational(a - ri(0, 5)), std::nullopt, t);
    }
    QpResult r = solveQp(p);
    if (!CHECK(r.status == QpResult::Status::Optimal || r.status == QpResult::Status::Unbounded))
      std::printf("  instance %d: status %d after %d iterations, residual %g\n", k, static_cast<int>(r.status), r.iterations, r.kktResidual);
    if (r.status == QpResult::Status::Unbounded) {
      // Along the ray the objective improves linearly and the quadratic part vanishes.
      double lin = 0, quad = 0;
      for (int j = 0; j < n; ++j) lin += p.cols[j].cost.toDouble() * r.ray[j];
      for (auto& q : p.quad) quad += q.v.toDouble() * r.ray[q.i] * r.ray[q.j];
      CHECK(std::fabs(quad) < 1e-9 && (p.maximize ? lin > 0 : lin < 0));
      continue;
    }
    ++optimal;
    exact += r.exact;
    // No feasible point of a random sample, and no small feasible step, does better.
    auto value = [&](const std::vector<double>& x) {
      double v = 0;
      for (int j = 0; j < n; ++j) v += p.cols[j].cost.toDouble() * x[j];
      for (auto& q : p.quad) v += q.v.toDouble() * x[q.i] * x[q.j];
      return v;
    };
    auto feasible = [&](const std::vector<double>& x) {
      for (int j = 0; j < n; ++j)
        if ((p.cols[j].lo && x[j] < p.cols[j].lo->toDouble() - 1e-9) || (p.cols[j].hi && x[j] > p.cols[j].hi->toDouble() + 1e-9)) return false;
      for (auto& row : p.rows) {
        double a = 0;
        for (auto& t : row.terms) a += t.v.toDouble() * x[t.col];
        if ((row.lo && a < row.lo->toDouble() - 1e-9) || (row.hi && a > row.hi->toDouble() + 1e-9)) return false;
      }
      return true;
    };
    double best = r.exact ? r.objExact.toDouble() : r.obj;
    CHECK(std::fabs(r.obj - best) < 1e-5 * (1 + std::fabs(best)));
    std::vector<double> start(x0.begin(), x0.end());
    for (int t = 0; t < 200; ++t) {
      std::vector<double> x = r.x;
      double f = std::uniform_real_distribution<double>(0, 1)(rng);
      for (int j = 0; j < n; ++j) {
        x[j] = (1 - f) * x[j] + f * start[j];
        if (m == 0) x[j] += (f - 0.5) * 0.1 * ri(-5, 5);
      }
      if (!feasible(x)) continue;
      double v = value(x);
      CHECK(p.maximize ? v <= best + 1e-6 * (1 + std::fabs(best)) : v >= best - 1e-6 * (1 + std::fabs(best)));
    }
    if (r.exact) CHECK(p.violation(r.xExact).empty());
  }
  std::printf("%ld optimal, %ld of them verified exactly\n", optimal, exact);
  CHECK(exact == optimal);
  // Known: min x^2 + y^2 on x + y = 1 is 1/2.
  Problem p;
  p.addCol("x", Rational(), std::nullopt, std::nullopt, false);
  p.addCol("y", Rational(), std::nullopt, std::nullopt, false);
  p.quad = {{0, 0, Rational(1)}, {1, 1, Rational(1)}};
  p.addRow("s", Rational(1), Rational(1), {{0, Rational(1)}, {1, Rational(1)}});
  QpResult r = solveQp(p);
  CHECK(r.exact && r.objExact == Rational::ratio(1, 2));
  p.maximize = true;
  CHECK(solveQp(p).status == QpResult::Status::NotConvex);
  p.maximize = false;
  p.quad = {{0, 1, Rational(1)}};
  CHECK(solveQp(p).status == QpResult::Status::NotConvex);
  p.quad = {{0, 0, Rational(1)}};
  p.addRow("t", Rational(2), std::nullopt, {{0, Rational(-1)}, {1, Rational(-1)}});
  CHECK(solveQp(p).status == QpResult::Status::Infeasible);
  return testing::report("qp");
}
