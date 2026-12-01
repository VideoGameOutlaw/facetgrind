// Network simplex against the LP solver, with its own optimality, cut and cycle certificates.
#include <cmath>
#include <random>

#include "check.hpp"
#include "io/formats.hpp"
#include "lp/lp_solve.hpp"
#include "net/network.hpp"

using namespace fg;

int main() {
  std::mt19937 rng(17);
  auto ri = [&](int a, int b) { return a + static_cast<int>(rng() % static_cast<unsigned>(b - a + 1)); };
  long seen[3] = {};
  for (int k = 0; k < testing::scaled(3000); ++k) {
    FlowNetwork g;
    int n = ri(2, 12), m = ri(1, 30);
    g.supply.assign(n, 0);
    bool negative = k % 3 == 0;
    for (int e = 0; e < m; ++e) {
      int u = ri(0, n - 1), v = ri(0, n - 1);
      if (u == v && k % 2) continue;
      int lo = rng() % 5 ? 0 : ri(0, 3);
      int cap = rng() % 4 ? lo + ri(0, 12) : -1;
      g.arcs.push_back({u, v, lo, cap, ri(negative ? -6 : 0, 10)});
    }
    if (k % 2) {  // supplies from a random flow, so that most instances are feasible
      for (auto& a : g.arcs) {
        int64_t f = a.lower + (a.capacity < 0 ? ri(0, 5) : static_cast<int64_t>(rng() % static_cast<unsigned long>(a.capacity - a.lower + 1)));
        g.supply[a.from] += f;
        g.supply[a.to] -= f;
      }
    } else {
      for (int s = 0; s < 3; ++s) {
        int u = ri(0, n - 1), v = ri(0, n - 1), q = ri(0, 8);
        g.supply[u] += q;
        g.supply[v] -= q;
      }
    }
    FlowResult r = solveFlow(g);
    std::string bad = checkFlow(g, r);
    if (!CHECK(bad.empty())) std::printf("  %s\n", bad.c_str());
    ++seen[static_cast<int>(r.status)];
    Problem p = flowAsProblem(g);
    LpData d = LpData::from(p);
    LpResult l = solveLp(d);
    Status want = r.status == FlowResult::Status::Optimal ? Status::Optimal : r.status == FlowResult::Status::Infeasible ? Status::Infeasible : Status::Unbounded;
    CHECK(l.status == want);
    if (want == Status::Optimal) CHECK(std::abs(l.obj - static_cast<double>(r.cost)) < 1e-6 * (1 + std::abs(l.obj)));
  }
  CHECK(seen[0] > 0 && seen[1] > 0 && seen[2] > 0);
  // A larger assignment problem is integral by itself and fast.
  FlowNetwork g;
  int s = 200;
  g.supply.assign(2 * s, 1);
  for (int j = 0; j < s; ++j) g.supply[s + j] = -1;
  for (int i = 0; i < s; ++i)
    for (int j = 0; j < s; ++j) g.arcs.push_back({i, s + j, 0, 1, ri(1, 1000)});
  FlowResult r = solveFlow(g);
  CHECK(r.status == FlowResult::Status::Optimal && checkFlow(g, r).empty());
  CHECK_THROWS(readDimacs("p min 2 1\na 1 3 0 1 1\n"));
  CHECK_THROWS(readDimacs("n 1 1\n"));
  CHECK_THROWS(readDimacs("p min 2 2\na 1 2 0 1 1\n"));
  std::printf("%ld optimal, %ld infeasible, %ld unbounded\n", seen[0], seen[1], seen[2]);
  return testing::report("net");
}
