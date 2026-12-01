// Sparse LU of a basis matrix: Markowitz pivoting with threshold, Forrest-Tomlin updates and
// hypersparse triangular solves.
#pragma once
#include <algorithm>
#include <cstddef>
#include <vector>

#include "model/problem.hpp"

namespace fg {

// A dense array plus, while it stays sparse, a list that covers its nonzeros.
struct SVec {
  std::vector<double> a;
  std::vector<int> idx;
  bool sparse = true;

  void resize(int m) {
    a.assign(static_cast<size_t>(m), 0.0);
    idx.clear();
    sparse = true;
  }
  void clear() {
    if (sparse)
      for (int i : idx) a[i] = 0;
    else
      std::fill(a.begin(), a.end(), 0.0);
    idx.clear();
    sparse = true;
  }
  template <class F>
  void forEach(F f) const {
    if (sparse) {
      for (int i : idx)
        if (a[i] != 0) f(i, a[i]);
    } else {
      for (int i = 0; i < static_cast<int>(a.size()); ++i)
        if (a[i] != 0) f(i, a[i]);
    }
  }
};

class Lu {
 public:
  // basis[r] holds variable indices: j < n structural, n + i the logical of row i (column -e_i).
  // On return basis is permuted so that basis[r] pivots on row r. Dependent columns are replaced
  // by logicals; the displaced variables are returned.
  std::vector<int> factor(const LpData& d, std::vector<int>& basis);

  void ftran(SVec& x, bool keepSpike = false);
  void btran(SVec& y);
  // Replaces the column of slot p. ftran(x, true) must have been called with the new column last.
  // Returns false when the update is numerically unsafe; the caller must refactor.
  bool update(int p, double pivot);

  int updates() const { return static_cast<int>(reta_.size()); }
  bool wantsRefactor() const { return updates() >= 80 || growth_ > 3.0 * static_cast<double>(base_) + 3.0 * m_; }

 private:
  struct Entry {
    int i;
    double v;
  };
  using Lists = std::vector<std::vector<Entry>>;
  struct RowEta {
    int p;
    std::vector<Entry> e;
  };
  // Topological order of everything reachable from the nonzeros of x; false if it is large.
  bool reach(const SVec& x, const Lists& adj, std::vector<int>& topo);
  void solveL(SVec& x);
  void solveLt(SVec& x);
  void solveU(SVec& x);
  void solveUt(SVec& x);

  int m_ = 0;
  Lists lcol_, lrow_;        // L, by pivot row and transposed
  std::vector<int> lseq_;    // pivot rows with a nonempty column of L, in order
  std::vector<int> ltseq_;   // rows in pivot order
  Lists ucol_, urow_;        // U without its diagonal, entries by slot
  std::vector<double> diag_;
  std::vector<int> seq_, where_;  // slots by position, with -1 for removed ones
  std::vector<RowEta> reta_;
  std::vector<Entry> spike_;
  std::vector<int> mark_, stackNode_, topo_;
  std::vector<size_t> stackPos_;
  int stamp_ = 0;
  double growth_ = 0;
  size_t base_ = 0;
};

}  // namespace fg
