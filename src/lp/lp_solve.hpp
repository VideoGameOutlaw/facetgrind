// LP driver: scaling, presolve, method choice, crossover and checks on the unscaled problem.
#pragma once
#include <string>

#include "lp/ipm.hpp"
#include "lp/simplex.hpp"

namespace fg {

enum class Method { Dual, Primal, Barrier };

struct LpOptions {
  Method method = Method::Dual;
  bool presolve = true;
  bool scale = true;
  bool crossover = true;  // after the barrier
  SimplexOptions simplex;
  const Basis* start = nullptr;
};

struct LpStats {
  int removedRows = 0, removedCols = 0;
  IpmInfo ipm;
  long mainIterations = 0, cleanupIterations = 0;
};

LpResult solveLp(const LpData& d, const LpOptions& o = {}, LpStats* stats = nullptr);

struct Residuals {
  double primal = 0, dual = 0, complementarity = 0, gap = 0;
  double worst() const;
};
// Scaled KKT residuals of an optimal result on the given problem.
Residuals kkt(const LpData& d, const LpResult& r);
// Violation of the certificate conditions, after normalising; negative margin means invalid.
double farkasMargin(const LpData& d, const std::vector<double>& y);
double rayMargin(const LpData& d, const std::vector<double>& ray);

struct Range {
  double lo, hi;
};
struct Ranging {
  std::vector<Range> cost;  // objective coefficients of columns, in the user's sense
  std::vector<Range> rhs;   // active side of each row: range over which the basis stays optimal
};
Ranging rangeAnalysis(const LpData& d, const LpResult& r);

}  // namespace fg
