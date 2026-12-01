// Convex quadratic programming: interior point, then an exact solve on the identified active set.
#pragma once
#include <string>

#include "lp/simplex.hpp"
#include "model/problem.hpp"

namespace fg {

struct QpResult {
  enum class Status { Optimal, Infeasible, Unbounded, NotConvex, Failed } status = Status::Failed;
  std::vector<double> x, y, d;  // multipliers in minimisation form: Qx + c - A'y - d = 0
  double obj = 0;               // user's sense
  int iterations = 0;
  double kktResidual = 0;
  bool exact = false;           // the rational point below satisfies the KKT conditions exactly
  std::vector<Rational> xExact;
  Rational objExact;
  std::vector<double> farkas, ray;
};

// Continuous problems only; the caller rejects integer variables.
QpResult solveQp(const Problem& p);
// Exact active set method for small problems; false when it gives up. Used when the result of the
// interior point method cannot be made exact.
bool activeSetQp(const Problem& p, QpResult& r);
// Exact test that the quadratic form (minimisation sense) is positive semidefinite.
bool isConvex(const Problem& p);

}  // namespace fg
