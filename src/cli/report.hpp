// Result texts shared by the commands.
#pragma once
#include <string>
#include <vector>

#include "lp/iis.hpp"
#include "lp/lp_solve.hpp"
#include "mip/mip.hpp"
#include "model/problem.hpp"

namespace fg {

struct Answer {
  std::string status;             // optimal, infeasible, unbounded, limit, nonconvex, failed
  std::string kind;               // lp, mip, qp
  bool hasObjective = false;
  double objective = 0;
  std::string exactObjective;     // empty unless proved exactly
  std::vector<double> x;
  std::vector<Rational> xExact;   // empty unless exact
  std::vector<double> activity, duals, reduced;  // user's sense of the duals: change of objective
  std::vector<double> farkas, ray;
  bool certificateExact = false;
  std::vector<std::pair<std::string, std::string>> info;  // key, JSON value
  std::vector<Range> costRange, rhsRange;
};

std::string answerJson(const Problem& p, const Answer& a);
std::string answerText(const Problem& p, const Answer& a);
std::string memberText(const Problem& p, const IisMember& m);

}  // namespace fg
