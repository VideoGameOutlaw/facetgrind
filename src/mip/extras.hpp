// Lazy tour constraints and column generation for models written in the modelling language.
#pragma once
#include "io/aml.hpp"
#include "mip/mip.hpp"

namespace fg {

// Separates cut-set constraints: every proper node set is left by at least two chosen edges.
LazyCallback tourCallback(const std::vector<LazyTour>& tours);

struct ColumnGenerationResult {
  Problem master;                // the final restricted master, integrality as declared
  int rounds = 0, columns = 0;
  bool converged = false;        // no column prices out, proved in exact arithmetic
  Rational lpBound;              // exact optimum of the full linear master, user's sense
  bool infeasible = false;
};

// Adds every column whose reduced cost is at most the given gap. A column left out cannot take a
// positive integer value in any solution within the gap of the LP bound, so solving the master
// afterwards is conclusive. Returns false when there are more than the limit, or when the pricing
// problems are not bounded pure integer programs.
bool enumerateColumns(const Model& m, ColumnGenerationResult& g, const Rational& gap, size_t limit = 5000);

ColumnGenerationResult generateColumns(const Model& m, int maxRounds = 2000);

}  // namespace fg
