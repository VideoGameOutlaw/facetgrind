// Homogeneous self-dual interior point method with Mehrotra's predictor-corrector.
#pragma once
#include "lp/simplex.hpp"

namespace fg {

struct IpmInfo {
  int iterations = 0;
  size_t factorNonzeros = 0;
  double primalResidual = 0, dualResidual = 0, gap = 0;
};

// x, activity, y and d of an interior point close to optimal, or an (approximate) certificate.
LpResult solveIpm(const LpData& d, IpmInfo* info = nullptr, double tol = 1e-8);

}  // namespace fg
