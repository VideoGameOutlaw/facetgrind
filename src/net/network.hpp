// Minimum cost flow by the network simplex method, on integers.
#pragma once
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

#include "model/problem.hpp"

namespace fg {

struct FlowNetwork {
  struct Arc {
    int from, to;
    int64_t lower, capacity, cost;  // capacity < 0: unlimited
  };
  std::vector<int64_t> supply;
  std::vector<Arc> arcs;
};

struct FlowResult {
  enum class Status { Optimal, Infeasible, Unbounded } status = Status::Infeasible;
  __int128 cost = 0;
  std::vector<int64_t> flow;
  std::vector<int64_t> potential;  // reduced cost of (u,v) is cost + potential[u] - potential[v]
  std::vector<int> witness;        // infeasible: node set whose supply cannot leave; unbounded: arcs of a cycle
  long pivots = 0;
};

FlowResult solveFlow(const FlowNetwork& g);
// Empty when the result is proved by its potentials, cut or cycle.
std::string checkFlow(const FlowNetwork& g, const FlowResult& r);
FlowNetwork readDimacs(std::string_view text);  // "p min" format
Problem flowAsProblem(const FlowNetwork& g);
std::string int128Text(__int128 v);

}  // namespace fg
