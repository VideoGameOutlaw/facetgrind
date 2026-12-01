// Sparse Cholesky of A D A' with approximate minimum degree ordering; dense columns of A are
// kept out of the factor and handled with a Woodbury correction.
#pragma once
#include <vector>

namespace fg {

struct SparseCols {  // m rows, n columns
  int m = 0, n = 0;
  std::vector<int> start{0}, index;
  std::vector<double> value;
};

class NormalSolver {
 public:
  void analyse(const SparseCols& a);
  // Factors A D A'. Dependent rows get an infinite pivot.
  void factor(const std::vector<double>& d);
  void solve(std::vector<double>& b) const;
  size_t factorNonzeros() const { return static_cast<size_t>(lp_.empty() ? 0 : lp_.back()); }
  size_t denseColumns() const { return dense_.size(); }

 private:
  void solveSparse(std::vector<double>& b) const;
  static std::vector<int> minimumDegree(const std::vector<std::vector<int>>& adj);

  const SparseCols* a_ = nullptr;
  std::vector<char> isDense_;
  std::vector<int> dense_;
  std::vector<int> perm_, inv_;
  // Row-wise copy of A (sparse columns only) in permuted row order.
  std::vector<int> rs_, ri_;
  std::vector<double> rv_;
  std::vector<int> parent_;
  std::vector<long> lp_;
  std::vector<int> li_;
  std::vector<double> lx_, diag_;
  std::vector<std::vector<double>> w_;  // L^-1 scaled dense columns
  std::vector<double> schur_;
};

}  // namespace fg
