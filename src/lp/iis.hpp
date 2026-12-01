// Irreducible infeasible subsystems of linear programs.
#pragma once
#include <vector>

#include "model/problem.hpp"

namespace fg {

struct IisMember {
  enum Kind { RowLo, RowHi, ColLo, ColHi } kind;
  int index;
};

struct Iis {
  bool found = false;
  std::vector<IisMember> members;
  std::vector<Rational> farkas;  // exact multipliers of the rows over the subsystem
};

// The relaxation must be infeasible. Every member is necessary: dropping any one of them leaves a
// feasible system. Both facts are established in exact arithmetic.
Iis findIis(const Problem& p);
// The problem restricted to the given members.
Problem subsystem(const Problem& p, const std::vector<IisMember>& members);

}  // namespace fg
