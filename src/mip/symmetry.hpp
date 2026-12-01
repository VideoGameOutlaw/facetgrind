#pragma once
#include <vector>

#include "model/problem.hpp"

namespace fg {

// Column permutations that map the problem to itself; each has been checked.
std::vector<std::vector<int>> findAutomorphisms(const Problem& p);
bool isAutomorphism(const Problem& p, const std::vector<int>& perm);
// Orbit representative of every column under the generators that fix all columns in `fixed`.
std::vector<int> orbits(int n, const std::vector<std::vector<int>>& gens, const std::vector<int>& fixed);

}  // namespace fg
