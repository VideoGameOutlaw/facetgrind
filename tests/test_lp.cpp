// Linear programs: all methods against each other and against exact arithmetic, with KKT and
// certificate checks, warm starts, ranging and infeasible subsystems.
#include <cmath>
#include <random>
#include <set>

#include "check.hpp"
#include "exact/exact_lp.hpp"
#include "io/formats.hpp"
#include "lp/iis.hpp"
#include "lp/lp_solve.hpp"
#include "lp/presolve.hpp"

using namespace fg;

static std::mt19937 rng(3);
static long long ri(long long a, long long b) { return a + static_cast<long long>(rng() % static_cast<unsigned long>(b - a + 1)); }

// Around a known interior point, so most instances have an optimum; duplicate rows add degeneracy.
static Problem randomLp(int n, int m, double density, bool wild) {
  Problem p;
  std::vector<long long> x;
  p.maximize = rng() % 2;
  for (int j = 0; j < n; ++j) {
    x.push_back(ri(0, 5));
    Bound lo = Rational(0), hi;
    if (rng() % 3 == 0) hi = Rational(x[j] + ri(0, 4));
    if (rng() % 9 == 0) lo.reset();
    if (rng() % 15 == 0) lo = hi = Rational(x[j]);
    p.addCol("x" + std::to_string(j), Rational(wild ? ri(-9, 9) : (p.maximize ? ri(-9, 1) : ri(-1, 9))), lo, hi, false);
  }
  for (int i = 0; i < m; ++i) {
    std::vector<Term> t;
    Rational a;
    for (int j = 0; j < n; ++j)
      if (static_cast<double>(rng() % 1000) < density * 1000) {
        Rational v(ri(-7, 9));
        if (wild && rng() % 4 == 0) {
          long long num = ri(1, 2000);
          v = v * Rational::ratio(num, ri(1, 200));
        }
        t.push_back({j, v});
        a += v * Rational(x[j]);
      }
    switch (rng() % 4) {
      case 0: p.addRow("r" + std::to_string(i), a, a, t); break;
      case 1: p.addRow("r" + std::to_string(i), a - Rational(ri(0, 4)), std::nullopt, t); break;
      case 2: p.addRow("r" + std::to_string(i), std::nullopt, a + Rational(ri(0, 4)), t); break;
      default: {
        Rational below = a - Rational(ri(0, 3));
        p.addRow("r" + std::to_string(i), below, a + Rational(ri(0, 3)), t);
      }
    }
  }
  return p;
}

static long ipmRuns = 0, ipmAgree = 0;

static void compare(const Problem& p) {
  LpData d = LpData::from(p);
  LpOptions o;
  LpResult first = solveLp(d, o);
  ExactLp e = ExactLp::from(p);
  ExactResult x = solveExact(e, first.basis);
  CHECK(x.status == first.status);
  if (x.status == Status::Optimal) CHECK(checkOptimal(e, x.x, x.y).empty());
  if (x.status == Status::Infeasible) CHECK(checkFarkas(e, x.farkas).empty());
  if (x.status == Status::Unbounded) CHECK(checkRay(e, x.ray).empty());
  double truth = x.obj.toDouble();
  for (int k = 0; k < 8; ++k) {
    LpOptions q;
    q.method = k % 3 == 0 ? Method::Dual : k % 3 == 1 ? Method::Primal : Method::Barrier;
    q.presolve = k < 4;
    q.scale = k % 4 != 1;
    q.simplex.perturb = k != 6;
    LpResult r = solveLp(d, q);
    if (!CHECK(r.status == x.status)) continue;
    if (r.status == Status::Optimal) {
      CHECK(std::fabs(r.obj - truth) < 1e-6 * (1 + std::fabs(truth)));
      CHECK(kkt(d, r).worst() < 1e-5);
      // The basis must be one: exact arithmetic accepts or repairs it with a handful of pivots.
      ExactResult v = solveExact(e, r.basis);
      CHECK(v.obj == x.obj);
    }
    if (r.status == Status::Infeasible) CHECK(farkasMargin(d, r.farkas) > 0);
    if (r.status == Status::Unbounded) CHECK(rayMargin(d, r.ray) > 0);
  }
  // Postsolve alone, without the crossover that could mend its duals.
  Presolve pre;
  if (pre.run(d) == Presolve::Outcome::Reduced) {
    LpOptions raw;
    raw.presolve = false;
    LpResult red = solveLp(pre.reduced(), raw);
    CHECK(red.status == x.status);
    if (red.status == Status::Optimal) {
      pre.postsolve(red);
      CHECK(kkt(d, red).worst() < 1e-6);
    }
  } else {
    CHECK(x.status != Status::Optimal);
  }
  if (d.m > 0) {
    IpmInfo info;
    LpResult inner = solveIpm(d, &info);
    ++ipmRuns;
    ipmAgree += inner.status == x.status && info.iterations < 60;
  }
  // Barrier without crossover: an interior point, optimal to tolerance.
  LpOptions ip;
  ip.method = Method::Barrier;
  ip.crossover = false;
  LpResult r = solveLp(d, ip);
  if (x.status == Status::Optimal && CHECK(r.status == Status::Optimal))
    CHECK(std::fabs(r.obj - truth) < 1e-5 * (1 + std::fabs(truth)));
}

static void ranging() {
  // The objective range of every column: just inside the basis stays optimal, outside it does not.
  for (int round = 0; round < testing::scaled(150); ++round) {
    Problem p = randomLp(6, 5, 0.6, false);
    LpData d = LpData::from(p);
    LpResult r = solveLp(d);
    if (r.status != Status::Optimal) continue;
    Ranging g = rangeAnalysis(d, r);
    for (int j = 0; j < d.n; ++j)
      for (int side = 0; side < 2; ++side) {
        double at = side ? g.cost[j].hi : g.cost[j].lo;
        if (std::fabs(at) >= kInf) continue;
        Problem q = p;
        Rational was = p.cols[j].cost;
        Rational near = was + (Rational::fromDouble(at) - was) * Rational::ratio(99, 100);
        q.cols[j].cost = near;
        LpData dq = LpData::from(q);
        LpResult s = solveLp(dq);
        double here = p.offset.toDouble();
        for (int k = 0; k < d.n; ++k) here += q.cols[k].cost.toDouble() * r.x[k];
        CHECK(s.status == Status::Optimal);
        CHECK(std::fabs((p.maximize ? -s.obj : s.obj) - here) < 1e-5 * (1 + std::fabs(here)));
      }
    for (int i = 0; i < d.m; ++i) {
      if (r.basis.at[d.n + i] == At::Basic || d.rlo[i] == d.rhi[i]) continue;
      bool lower = r.basis.at[d.n + i] == At::Lower;
      for (int side = 0; side < 2; ++side) {
        double at = side ? g.rhs[i].hi : g.rhs[i].lo;
        if (std::fabs(at) >= kInf) continue;
        Problem q = p;
        Bound& b = lower ? q.rows[i].lo : q.rows[i].hi;
        Rational old = *b;
        Rational moved = old + (Rational::fromDouble(at) - old) * Rational::ratio(99, 100);
        if ((q.rows[i].lo && q.rows[i].hi) && (lower ? moved > *q.rows[i].hi : moved < *q.rows[i].lo)) continue;
        b = moved;
        LpData dq = LpData::from(q);
        LpResult s = solveLp(dq);
        if (!CHECK(s.status == Status::Optimal)) continue;
        // Within the range the objective moves along the dual.
        double expect = r.obj + r.y[i] * (moved - old).toDouble();
        CHECK(std::fabs(s.obj - expect) < 1e-5 * (1 + std::fabs(expect)));
      }
    }
  }
}

static void iis() {
  int found = 0;
  for (int round = 0; round < testing::scaled(150); ++round) {
    Problem p = randomLp(5, 7, 0.5, true);
    for (auto& r : p.rows)
      if (rng() % 2) {
        if (r.lo) r.lo = *r.lo + Rational(ri(0, 12));
        if (r.hi && (!r.lo || *r.hi < *r.lo)) r.hi = r.lo;
      }
    Iis q = findIis(p);
    LpData d = LpData::from(p);
    CHECK(q.found == (solveLp(d).status == Status::Infeasible));
    if (!q.found) continue;
    ++found;
    auto status = [](const Problem& s) {
      LpData sd = LpData::from(s);
      LpOptions o;
      o.presolve = false;
      return solveExact(ExactLp::from(s), solveLp(sd, o).basis).status;
    };
    CHECK(status(subsystem(p, q.members)) == Status::Infeasible);
    for (size_t k = 0; k < q.members.size(); ++k) {
      auto less = q.members;
      less.erase(less.begin() + static_cast<long>(k));
      CHECK(status(subsystem(p, less)) == Status::Optimal);
    }
  }
  CHECK(found > 0);
}

static void known() {
  // Klee-Minty cube: the optimum is 5^n.
  for (int n = 2; n <= 9; ++n) {
    Problem p;
    p.maximize = true;
    Rational pw(1), five(1);
    for (int j = 0; j < n; ++j) five *= Rational(5);
    Rational c(1);
    std::vector<Rational> two(n);
    for (int j = n; j-- > 0;) {
      two[j] = c;
      c *= Rational(2);
    }
    for (int j = 0; j < n; ++j) p.addCol("x" + std::to_string(j), two[j], Rational(0), std::nullopt, false);
    Rational rhs(1);
    for (int i = 0; i < n; ++i) {
      rhs *= Rational(5);
      std::vector<Term> t;
      Rational f(4);
      for (int j = i; j-- > 0;) {
        t.push_back({j, f});
        f *= Rational(2);
      }
      t.push_back({i, Rational(1)});
      p.addRow("r" + std::to_string(i), std::nullopt, rhs, t);
    }
    for (Method m : {Method::Dual, Method::Primal, Method::Barrier}) {
      LpOptions o;
      o.method = m;
      o.presolve = false;
      LpData d = LpData::from(p);
      LpResult r = solveLp(d, o);
      CHECK(r.status == Status::Optimal && std::fabs(-r.obj - five.toDouble()) < 1e-6 * five.toDouble());
      CHECK(solveExact(ExactLp::from(p), r.basis).obj == -five);
    }
  }
  // A basis that is optimal in floating point only: 1e-9 is inside every tolerance.
  Problem t;
  t.addCol("x", Rational(1), Rational(0), std::nullopt, false);
  t.addCol("y", Rational(1), Rational(0), std::nullopt, false);
  t.addRow("a", Rational(1), std::nullopt, {{0, Rational(1)}, {1, Rational::parse("0.999999999")}});
  LpData d = LpData::from(t);
  LpResult r = solveLp(d);
  Basis wrong = r.basis;
  wrong.at = {At::Lower, At::Basic, At::Lower};  // y = 1/0.999999999, slightly worse
  ExactResult x = solveExact(ExactLp::from(t), wrong);
  CHECK(x.status == Status::Optimal && !x.startWasOptimal && x.pivots == 1 && x.obj == Rational(1));
  // Infeasible by 1e-12: floating point cannot see it, the rationals can.
  Problem s;
  s.addCol("x", Rational(1), Rational(0), Rational(1), false);
  s.addRow("a", Rational::parse("1.000000000001"), std::nullopt, {{0, Rational(1)}});
  ExactResult q = solveExact(ExactLp::from(s), Basis{});
  CHECK(q.status == Status::Infeasible && checkFarkas(ExactLp::from(s), q.farkas).empty());
  // A row whose sides cross.
  Problem cr;
  cr.addCol("x", Rational(1), std::nullopt, std::nullopt, false);
  cr.addRow("bad", Rational(3), Rational(2), {{0, Rational(1)}});
  LpData cd = LpData::from(cr);
  CHECK(solveLp(cd).status == Status::Infeasible && farkasMargin(cd, solveLp(cd).farkas) > 0);
  CHECK(solveExact(ExactLp::from(cr), Basis{}).status == Status::Infeasible);
  CHECK(findIis(cr).members.size() == 2);
  // Warm start from the optimal basis needs no pivots.
  Problem w = randomLp(40, 30, 0.2, false);
  LpData wd = LpData::from(w);
  LpResult wr = solveLp(wd);
  if (wr.status == Status::Optimal) {
    Basis b = readBasis(writeBasis(w, wr.basis), w);
    LpOptions o;
    o.start = &b;
    o.simplex.perturb = false;
    LpResult again = solveLp(wd, o);
    CHECK(again.status == Status::Optimal && again.iterations <= 2);
  }
}

static void presolveCounts() {
  // A chain of singleton and doubleton rows disappears completely.
  Problem p;
  for (int j = 0; j < 6; ++j) p.addCol("x" + std::to_string(j), Rational(1), Rational(0), Rational(10), false);
  p.addRow("s", Rational(2), Rational(2), {{0, Rational(1)}});
  for (int j = 0; j + 1 < 6; ++j) p.addRow("d" + std::to_string(j), Rational(1), Rational(1), {{j + 1, Rational(1)}, {j, Rational(-1)}});
  LpData d = LpData::from(p);
  Presolve pre;
  CHECK(pre.run(d) == Presolve::Outcome::Reduced);
  CHECK(pre.reduced().m == 0 && pre.reduced().n == 0);
  LpResult r = solveLp(d);
  CHECK(r.status == Status::Optimal && std::fabs(r.obj - 27) < 1e-9 && kkt(d, r).worst() < 1e-9);
}

static void forcing() {
  // A row that pins three columns: its multiplier has to suit the most demanding one.
  Problem p;
  for (int c : {-2, -7, -3}) p.addCol("x" + std::to_string(p.cols.size()), Rational(c), Rational(0), std::nullopt, false);
  p.addRow("pin", std::nullopt, Rational(0), {{0, Rational(1)}, {1, Rational(1)}, {2, Rational(1)}});
  p.addRow("other", std::nullopt, Rational(5), {{0, Rational(1)}, {1, Rational(2)}, {2, Rational(-1)}});
  LpData d = LpData::from(p);
  Presolve pre;
  CHECK(pre.run(d) == Presolve::Outcome::Reduced && pre.reduced().n == 0);
  LpResult r = solveLp(pre.reduced());
  pre.postsolve(r);
  CHECK(kkt(d, r).worst() < 1e-12 && r.y[0] == -7);
}

int main() {
  known();
  forcing();
  presolveCounts();
  for (int k = 0; k < testing::scaled(500); ++k) {
    int n = static_cast<int>(ri(1, 14)), m = static_cast<int>(ri(0, 12));
    compare(randomLp(n, m, 0.1 * static_cast<double>(ri(2, 9)), k % 2 == 0));
  }
  for (int k = 0; k < testing::scaled(12); ++k) compare(randomLp(60, 45, 0.08, k % 2 == 0));
  std::printf("interior point alone: %ld of %ld answers agree\n", ipmAgree, ipmRuns);
  CHECK(ipmAgree * 100 >= ipmRuns * 97);
  ranging();
  iis();
  return testing::report("lp");
}
