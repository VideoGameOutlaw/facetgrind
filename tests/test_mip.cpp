// Integer programs against full enumeration, with certificates, cut families one at a time,
// determinism across thread counts, symmetry and lazy rows.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <functional>
#include <random>

#include "check.hpp"
#include "io/aml.hpp"
#include "mip/extras.hpp"
#include "mip/mip.hpp"
#include "mip/symmetry.hpp"

using namespace fg;

static std::mt19937 rng(5);
static int ri(int a, int b) { return a + static_cast<int>(rng() % static_cast<unsigned>(b - a + 1)); }

struct Instance {
  int n, m;
  std::vector<int> cost, lo, hi;
  std::vector<std::vector<int>> a;
  std::vector<int> rlo, rhi;  // +-1000000 for none
  bool maximise;
};
constexpr int kNone = 1000000;

static Instance random(int style) {
  Instance p;
  p.n = ri(2, style == 2 ? 10 : 8);
  p.m = ri(1, 6);
  p.maximise = rng() % 2;
  for (int j = 0; j < p.n; ++j) {
    p.cost.push_back(ri(-9, 9));
    bool bin = style == 2 || rng() % 2;
    p.lo.push_back(bin ? 0 : ri(-2, 0));
    p.hi.push_back(bin ? 1 : p.lo.back() + ri(1, 3));
  }
  for (int i = 0; i < p.m; ++i) {
    std::vector<int> row;
    int sum = 0;
    for (int j = 0; j < p.n; ++j) {
      int v = style == 1 ? ri(0, 1) : style == 2 ? ri(0, 30) : (rng() % 4 ? ri(-9, 9) : 0);
      row.push_back(v);
      sum += v * (p.lo[j] + p.hi[j]);
    }
    int b = sum / 2 + ri(-3, 3);
    int kind = ri(0, 5);
    p.rlo.push_back(kind == 0 || kind == 1 || kind == 5 ? b : -kNone);
    p.rhi.push_back(kind == 0 ? (style == 1 ? b : b + ri(0, 2)) : kind == 1 ? kNone : kind == 5 ? b + ri(1, 5) : b);
    if (kind > 1 && kind < 5) p.rlo.back() = -kNone;
    p.a.push_back(std::move(row));
  }
  return p;
}

static Problem toProblem(const Instance& q) {
  Problem p;
  p.maximize = q.maximise;
  for (int j = 0; j < q.n; ++j) p.addCol("x" + std::to_string(j), Rational(q.cost[j]), Rational(q.lo[j]), Rational(q.hi[j]), true);
  for (int i = 0; i < q.m; ++i) {
    std::vector<Term> t;
    for (int j = 0; j < q.n; ++j) t.push_back({j, Rational(q.a[i][j])});
    p.addRow("r" + std::to_string(i), q.rlo[i] <= -kNone ? Bound() : Bound(Rational(q.rlo[i])),
             q.rhi[i] >= kNone ? Bound() : Bound(Rational(q.rhi[i])), t);
  }
  return p;
}

static bool enumerate(const Instance& q, long& best) {
  bool any = false;
  std::vector<int> x(q.n), act(q.m, 0);
  std::function<void(int, long)> go = [&](int j, long obj) {
    if (j == q.n) {
      for (int i = 0; i < q.m; ++i)
        if (act[i] < q.rlo[i] || act[i] > q.rhi[i]) return;
      if (!any || (q.maximise ? obj > best : obj < best)) best = obj;
      any = true;
      return;
    }
    for (int v = q.lo[j]; v <= q.hi[j]; ++v) {
      for (int i = 0; i < q.m; ++i) act[i] += q.a[i][j] * v;
      go(j + 1, obj + static_cast<long>(q.cost[j]) * v);
      for (int i = 0; i < q.m; ++i) act[i] -= q.a[i][j] * v;
    }
  };
  go(0, 0);
  return any;
}

static void judge(const Problem& p, const MipResult& r, bool feasible, long best) {
  if (!CHECK(r.status == (feasible ? MipResult::Status::Optimal : MipResult::Status::Infeasible))) return;
  if (!feasible) return;
  CHECK(r.obj == Rational(static_cast<long long>(best)));
  CHECK(p.violation(r.x).empty());
}

int main() {
  long cuts[kCutKinds] = {}, nodes = 0, orbital = 0, conflicts = 0, infeasible = 0;
  long total = testing::scaled(6000);
  for (long k = 0; k < total; ++k) {
    Instance q = random(static_cast<int>(k % 3));
    Problem p = toProblem(q);
    long best = 0;
    bool feasible = enumerate(q, best);
    infeasible += !feasible;
    MipOptions o;
    switch (k % 8) {
      case 1: o.heuristics = false; o.probing = false; break;
      case 2: o.cutMask = 1U << (k / 8 % kCutKinds); o.heuristics = false; break;
      case 3: o.cuts = false; o.heuristics = false; o.branch = MipOptions::Branch::MostFractional; break;
      case 4: o.select = MipOptions::Select::DepthFirst; o.branch = MipOptions::Branch::PseudoCost; break;
      case 5: o.select = MipOptions::Select::BestBound; o.threads = 3; break;
      case 6: o.cuts = false; o.probing = false; o.heuristics = false; break;
      case 7: o.conflicts = false; o.symmetry = false; break;
      default: break;
    }
    MipResult r = solveMip(p, o);
    judge(p, r, feasible, best);
    for (unsigned c = 0; c < kCutKinds; ++c) cuts[c] += r.stats.cutsFound[c];
    nodes += r.stats.nodes;
    orbital += r.stats.orbitalFixings;
    conflicts += r.stats.conflictRows;
  }
  std::printf("%ld instances, %ld infeasible, %ld nodes, %ld conflict rows, %ld orbital fixings, cuts", total, infeasible, nodes, conflicts, orbital);
  for (unsigned c = 0; c < kCutKinds; ++c) {
    std::printf(" %s %ld", cutName(c), cuts[c]);
    if (c != kFlowCover && total >= 6000) CHECK(cuts[c] > 0);
  }
  std::printf("\n");

  // Larger instances: any setting gives the same optimum; any thread count gives the same run.
  for (int k = 0; k < testing::scaled(12); ++k) {
    Problem p;
    p.maximize = true;
    int n = 25;
    for (int j = 0; j < n; ++j) {
      Rational cost(ri(10, 60));
      p.addCol("x" + std::to_string(j), cost, Rational(0), Rational(ri(1, 2)), true);
    }
    for (int i = 0; i < 4; ++i) {
      std::vector<Term> t;
      int sum = 0;
      for (int j = 0; j < n; ++j) {
        int w = ri(5, 60);
        sum += w;
        t.push_back({j, Rational(w)});
      }
      p.addRow("k" + std::to_string(i), std::nullopt, Rational(sum / 2), t);
    }
    MipOptions o;
    MipResult first = solveMip(p, o);
    CHECK(first.status == MipResult::Status::Optimal);
    for (int threads = 2; threads <= 4; ++threads) {
      o.threads = threads;
      MipResult r = solveMip(p, o);
      CHECK(r.obj == first.obj && r.x == first.x && r.stats.nodes == first.stats.nodes && r.stats.lpIterations == first.stats.lpIterations);
    }
    o.threads = 1;
    o.proof = true;
    MipResult pr = solveMip(p, o);
    o.threads = 4;
    MipResult pr4 = solveMip(p, o);
    CHECK(pr.obj == first.obj && pr.proof == pr4.proof && !pr.proof.empty());
    for (unsigned c = 0; c < kCutKinds; ++c) {
      MipOptions q;
      q.cutMask = 1U << c;
      q.heuristics = c % 2;
      q.symmetry = false;
      CHECK(solveMip(p, q).obj == first.obj);
    }
  }

  // Lot sizing: every family that applies must close part of the gap and keep the optimum.
  for (int k = 0; k < testing::scaled(5); ++k) {
    Problem p;
    int T = 7, prev = -1;
    for (int t = 0; t < T; ++t) {
      std::string n = std::to_string(t);
      int make = p.addCol("m" + n, Rational(1), Rational(0), std::nullopt, false);
      int on = p.addCol("b" + n, Rational(ri(30, 60)), Rational(0), Rational(1), true);
      int stock = p.addCol("s" + n, Rational(ri(1, 2)), Rational(0), std::nullopt, false);
      Rational need(ri(8, 30));
      std::vector<Term> bal{{make, Rational(1)}, {stock, Rational(-1)}};
      if (prev >= 0) bal.push_back({prev, Rational(1)});
      p.addRow("bal" + n, need, need, bal);
      p.addRow("sw" + n, std::nullopt, Rational(0), {{make, Rational(1)}, {on, Rational(-60)}});
      prev = stock;
    }
    MipOptions plain;
    plain.cuts = false;
    MipResult base = solveMip(p, plain);
    CHECK(base.status == MipResult::Status::Optimal);
    for (unsigned c : {kGomory, kMir, kFlowCover}) {
      MipOptions q;
      q.cutMask = 1U << c;
      q.heuristics = false;
      q.proof = true;
      MipResult r = solveMip(p, q);
      CHECK(r.status == MipResult::Status::Optimal && r.obj == base.obj && !r.proof.empty());
      CHECK(r.stats.cutsFound[c] > 0);
      CHECK(r.stats.rootBoundWithCuts > r.stats.rootBound + 0.2 * (r.obj.toDouble() - r.stats.rootBound));
      CHECK(r.stats.rootBoundWithCuts <= r.obj.toDouble() + 1e-6);
    }
  }

  // Orbits under the generators that keep the given columns in place.
  std::vector<std::vector<int>> gens{{1, 0, 2, 3}, {0, 2, 1, 3}};
  CHECK((orbits(4, gens, {}) == std::vector<int>{0, 0, 0, 3}));
  CHECK((orbits(4, gens, {0}) == std::vector<int>{0, 1, 1, 3}));
  CHECK((orbits(4, gens, {0, 2}) == std::vector<int>{0, 1, 2, 3}));
  // Symmetry: interchangeable machines. Orbital fixing must fire and must not lose the optimum.
  long fixings = 0;
  for (int k = 0; k < testing::scaled(20); ++k) {
    Problem p;
    int jobs = ri(5, 7), machines = 3;
    std::vector<int> size;
    for (int i = 0; i < jobs; ++i) size.push_back(ri(3, 17));
    std::vector<std::vector<Term>> load(machines);
    for (int i = 0; i < jobs; ++i) {
      std::vector<Term> one;
      for (int m = 0; m < machines; ++m) {
        int j = p.addCol("a" + std::to_string(i) + "_" + std::to_string(m), Rational(), Rational(0), Rational(1), true);
        one.push_back({j, Rational(1)});
        load[m].push_back({j, Rational(size[i])});
      }
      p.addRow("job" + std::to_string(i), Rational(1), Rational(1), one);
    }
    int span = p.addCol("span", Rational(1), Rational(0), std::nullopt, true);
    for (int m = 0; m < machines; ++m) {
      load[m].push_back({span, Rational(-1)});
      p.addRow("m" + std::to_string(m), std::nullopt, Rational(0), load[m]);
    }
    for (auto& g : findAutomorphisms(p)) CHECK(isAutomorphism(p, g));
    MipOptions on, off;
    on.cuts = off.cuts = false;
    on.heuristics = off.heuristics = false;
    off.symmetry = false;
    MipResult a = solveMip(p, on), b = solveMip(p, off);
    CHECK(a.status == MipResult::Status::Optimal && a.obj == b.obj);
    CHECK(a.stats.generators >= 2);
    fixings += a.stats.orbitalFixings;
    // Enumeration.
    long best = 1 << 30, combos = 1;
    for (int i = 0; i < jobs; ++i) combos *= machines;
    for (long c = 0; c < combos; ++c) {
      long l[3] = {0, 0, 0}, v = c;
      for (int i = 0; i < jobs; ++i, v /= machines) l[v % machines] += size[i];
      best = std::min(best, std::max({l[0], l[1], l[2]}));
    }
    CHECK(a.obj == Rational(static_cast<long long>(best)));
  }
  if (testing::scaled(20) >= 20) CHECK(fixings > 0);

  // Lazy rows: tours against dynamic programming.
  for (int k = 0; k < testing::scaled(12); ++k) {
    int n = ri(5, 9);
    std::vector<std::vector<int>> d(n, std::vector<int>(n, 0));
    Problem p;
    LazyTour t;
    std::vector<std::vector<Term>> deg(n);
    for (int i = 0; i < n; ++i) t.nodes.push_back(std::to_string(i));
    for (int i = 0; i < n; ++i)
      for (int j = i + 1; j < n; ++j) {
        bool near = (i < n / 2) == (j < n / 2);  // two clusters invite subtours
        d[i][j] = d[j][i] = near ? ri(1, 9) : ri(20, 40);
        int c = p.addCol("e" + std::to_string(i) + "_" + std::to_string(j), Rational(d[i][j]), Rational(0), Rational(1), true);
        t.edges.push_back({i, j, c});
        deg[i].push_back({c, Rational(1)});
        deg[j].push_back({c, Rational(1)});
      }
    for (int i = 0; i < n; ++i) p.addRow("d" + std::to_string(i), Rational(2), Rational(2), deg[i]);
    MipOptions o;
    o.lazy = tourCallback({t});
    MipResult r = solveMip(p, o);
    std::vector<std::vector<int>> f(1u << n, std::vector<int>(n, 1 << 28));
    f[1][0] = 0;
    for (unsigned s = 1; s < 1u << n; ++s)
      for (int v = 0; v < n; ++v)
        if (f[s][v] < 1 << 28)
          for (int w = 0; w < n; ++w)
            if (!(s >> w & 1)) f[s | 1u << w][w] = std::min(f[s | 1u << w][w], f[s][v] + d[v][w]);
    int best = 1 << 28;
    for (int v = 1; v < n; ++v) best = std::min(best, f[(1u << n) - 1][v] + d[v][0]);
    CHECK(r.status == MipResult::Status::Optimal && r.obj == Rational(best));
  }

  // Edge cases.
  Problem e;
  CHECK(solveMip(e).status == MipResult::Status::Optimal);
  e.addCol("x", Rational(1), Rational::parse("0.4"), Rational::parse("0.6"), true);
  MipOptions pr;
  pr.proof = true;
  MipResult none = solveMip(e, pr);
  CHECK(none.status == MipResult::Status::Infeasible && none.proof.find("RTP infeas") != std::string::npos);
  Problem u;
  u.addCol("x", Rational(-1), Rational(0), std::nullopt, true);
  CHECK(solveMip(u).status == MipResult::Status::Unbounded);
  Problem eq;  // 2x + 2y = 7 has a feasible relaxation
  eq.addCol("x", Rational(1), Rational(0), Rational(50), true);
  eq.addCol("y", Rational(1), Rational(0), Rational(50), true);
  eq.addRow("odd", Rational(7), Rational(7), {{0, Rational(2)}, {1, Rational(2)}});
  MipResult odd = solveMip(eq, pr);
  CHECK(odd.status == MipResult::Status::Infeasible && !odd.proof.empty());
  Problem cross;
  cross.addCol("x", Rational(1), Rational(0), Rational(9), true);
  cross.addRow("bad", Rational(3), Rational(2), {{0, Rational(1)}});
  MipResult crossed = solveMip(cross, pr);
  CHECK(crossed.status == MipResult::Status::Infeasible && !crossed.proof.empty());
  Problem ray = u;  // unbounded relaxation, but no integer point
  ray.addCol("y", Rational(), Rational(0), Rational(1), true);
  ray.addRow("half", Rational(1), Rational(1), {{1, Rational(2)}});
  CHECK(solveMip(ray).status == MipResult::Status::Infeasible);
  // Optimality that only exact arithmetic can tell apart: 1e-10 separates two points.
  Problem tie;
  tie.maximize = true;
  tie.addCol("x", Rational(1), Rational(0), Rational(1), true);
  tie.addCol("y", Rational::parse("1.0000000001"), Rational(0), Rational(1), true);
  tie.addRow("one", std::nullopt, Rational(1), {{0, Rational(1)}, {1, Rational(1)}});
  MipResult fine = solveMip(tie, pr);
  CHECK(fine.status == MipResult::Status::Optimal && fine.obj == Rational::parse("1.0000000001"));
  return testing::report("mip");
}
