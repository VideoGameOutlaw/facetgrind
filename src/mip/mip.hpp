// Branch and cut.
#pragma once
#include <functional>
#include <string>
#include <vector>

#include "lp/simplex.hpp"
#include "model/problem.hpp"

namespace fg {

// Called with a candidate point. Returns violated constraints that every feasible solution of the
// full problem satisfies. integral tells whether the point would otherwise be accepted.
using LazyCallback = std::function<std::vector<Row>(const std::vector<double>& x, bool integral)>;

struct MipOptions {
  int threads = 1;             // 1 to 4; the result does not depend on it
  long nodeLimit = 1'000'000;
  double timeLimit = 1e18;     // seconds; the only setting that makes runs irreproducible
  bool proof = false;
  bool cuts = true;
  bool heuristics = true;
  bool probing = true;
  bool conflicts = true;
  bool symmetry = true;        // orbital fixing; off in proof mode
  enum class Select { Hybrid, BestBound, DepthFirst } select = Select::Hybrid;
  enum class Branch { Reliability, PseudoCost, MostFractional } branch = Branch::Reliability;
  unsigned cutMask = ~0U;      // see CutKind
  LazyCallback lazy;
  int depth = 0;               // recursion level of sub-problems
  std::vector<std::vector<Rational>> starts;  // known solutions to try
};

enum CutKind : unsigned { kGomory, kMir, kCover, kFlowCover, kClique, kZeroHalf, kCutKinds };
const char* cutName(unsigned k);

struct MipStats {
  long nodes = 0, lpIterations = 0, lazyRows = 0, strongBranches = 0, conflictRows = 0, propagations = 0;
  long cutsFound[kCutKinds] = {}, cutsKept = 0, boundsTightened = 0, probes = 0, orbitalFixings = 0;
  int generators = 0;
  long subMips = 0;
  double rootBound = 0, rootBoundWithCuts = 0;
  std::string heuristicsWon;
  size_t proofLines = 0, proofBytes = 0, exactFallbacks = 0, exactBranchings = 0;
};

struct MipResult {
  // Unbounded: x is a feasible point and the relaxation has no finite optimum.
  enum class Status { Optimal, Infeasible, Unbounded, Limit } status = Status::Limit;
  bool hasSolution = false;
  std::vector<Rational> x;
  Rational obj;        // in the user's sense, offset included, exact
  double bound = 0;    // proven bound in the user's sense
  std::string proof;
  MipStats stats;
  std::vector<Row> lazyRows;
};

MipResult solveMip(const Problem& p, const MipOptions& o = {});

}  // namespace fg
