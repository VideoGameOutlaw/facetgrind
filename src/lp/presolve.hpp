// LP presolve with a postsolve that restores primal and dual values.
#pragma once
#include <utility>
#include <vector>

#include "lp/simplex.hpp"

namespace fg {

class Presolve {
 public:
  enum class Outcome { Reduced, Infeasible, Unbounded };
  Outcome run(const LpData& d);
  const LpData& reduced() const { return out_; }
  // Maps x and y of the reduced problem back; activity, d and obj are recomputed.
  void postsolve(LpResult& r) const;
  int removedRows() const { return d_->m - out_.m; }
  int removedCols() const { return d_->n - out_.n; }

 private:
  enum class Kind { FixCol, SingletonRow, ForcingRow, FreeColumn, Doubleton };
  struct Op {
    Kind kind;
    int row = -1, col = -1, other = -1;
    double value = 0;               // fixed value, or right-hand side
    double coef = 0, coefOther = 0;
    double cost = 0;                // objective coefficient of col at that time
    double lo = 0, hi = 0;          // bounds before the reduction
    bool tightLo = false, tightHi = false;
    std::vector<std::pair<int, double>> rowTerms;
    std::vector<std::pair<int, double>> colTerms;
    std::vector<int> atUpper;       // for forcing rows: which columns sit at their upper bound
  };
  using Vec = std::vector<std::pair<int, double>>;
  void removeRow(int i);
  void removeCol(int j);
  void fixCol(int j, double v);
  bool rowPass(int i);
  bool colPass(int j);
  bool tighten(int j, double lo, double hi);  // false when the bounds cross
  void touchRow(int i);
  void touchCol(int j);

  const LpData* d_ = nullptr;
  std::vector<Vec> rows_, cols_;
  std::vector<char> rowGone_, colGone_, rowQueued_, colQueued_;
  std::vector<int> rowQ_, colQ_;
  std::vector<double> cost_, lo_, hi_, rlo_, rhi_;
  double offset_ = 0;
  std::vector<Op> ops_;
  std::vector<int> colMap_, rowMap_;
  LpData out_;
  Outcome outcome_ = Outcome::Reduced;
};

}  // namespace fg
