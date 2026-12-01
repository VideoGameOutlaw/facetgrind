// Rational linear programming: verification of a floating point basis and repair by exact pivots.
#pragma once
#include <string>
#include <vector>

#include "lp/simplex.hpp"
#include "model/problem.hpp"

namespace fg {

// Minimisation form. Rows may be appended (cuts) and bounds changed (nodes).
struct ExactLp {
  std::vector<Rational> cost;
  std::vector<Bound> lo, hi;
  std::vector<Row> rows;
  Rational offset;
  static ExactLp from(const Problem& p);
  int n() const { return static_cast<int>(cost.size()); }
  int m() const { return static_cast<int>(rows.size()); }
};

// LU of the square part of a basis: basic structurals against rows whose logical is nonbasic.
class ExactKernel {
 public:
  using SparseRow = std::vector<std::pair<int, Rational>>;
  // Returns false when singular.
  bool factor(std::vector<SparseRow> rows, int size);
  std::vector<Rational> solve(std::vector<Rational> b) const;   // K x = b
  std::vector<Rational> solveT(std::vector<Rational> c) const;  // K' y = c

 private:
  int k_ = 0;
  struct Step {
    int row, col;
    Rational pivot;
    SparseRow upper;                                // rest of the pivot row
    std::vector<std::pair<int, Rational>> lower;    // multipliers by row
  };
  std::vector<Step> steps_;
};

struct ExactResult {
  Status status = Status::Failed;
  std::vector<Rational> x, activity, y, d;
  Rational obj;
  Basis basis;
  std::vector<Rational> farkas, ray;
  int pivots = 0;           // exact pivots needed to repair the basis
  bool startWasOptimal = false;
  size_t maxBits = 0;       // size of the largest number in the solution
};

ExactResult solveExact(const ExactLp& lp, const Basis& start, int maxPivots = 20000);

// Independent checks on final answers; each returns an empty string on success.
std::string checkOptimal(const ExactLp& lp, const std::vector<Rational>& x, const std::vector<Rational>& y);
std::string checkFarkas(const ExactLp& lp, const std::vector<Rational>& y);
std::string checkRay(const ExactLp& lp, const std::vector<Rational>& ray);

// Lower bound on the optimum proved by the row multipliers y, or nothing when a reduced cost
// points at an infinite bound.
std::optional<Rational> dualBound(const ExactLp& lp, const std::vector<Rational>& y);

}  // namespace fg
