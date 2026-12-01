// Bounded revised simplex, primal and dual, on A x - r = 0 with logical variables r for the rows.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "lp/lu.hpp"
#include "model/problem.hpp"

namespace fg {

enum class Status { Optimal, Infeasible, Unbounded, IterLimit, Cutoff, Failed };
const char* statusName(Status s);

enum class At : uint8_t { Lower, Basic, Upper, Free };

struct Basis {
  std::vector<At> at;  // n structurals, then m logicals
  bool empty() const { return at.empty(); }
};

struct LpResult {
  Status status = Status::Failed;
  double obj = 0;  // minimisation form, offset included
  std::vector<double> x, activity, y, d;
  Basis basis;
  std::vector<double> farkas;  // row multipliers proving infeasibility
  std::vector<double> ray;     // primal direction proving unboundedness
  long iterations = 0;
};

struct SimplexOptions {
  double primalTol = 1e-7;
  double dualTol = 1e-7;
  long maxIter = 10'000'000;
  double cutoff = kInf;  // dual simplex stops once the bound passes this
  bool perturb = true;
  bool bland = false;  // primal only: smallest-index rule, no perturbation
};

class Simplex {
 public:
  // The LpData must outlive the solver. Bounds are copied and may be changed with setBounds.
  void load(const LpData& d);
  void setColBounds(int j, double lo, double hi);
  void setBasis(const Basis& b);
  Basis basis() const;
  void slackBasis();

  Status dual(const SimplexOptions& o);
  Status primal(const SimplexOptions& o);
  // Dual when that looks natural, then whatever clean-up is needed.
  Status solve(const SimplexOptions& o);

  LpResult result(Status s) const;
  double objective() const;
  const std::vector<double>& values() const { return x_; }
  const std::vector<double>& reducedCosts() const { return dj_; }
  const std::vector<int>& heads() const { return head_; }
  const std::vector<double>& duals() const { return y_; }
  long iterations() const { return iter_; }
  // Simplex tableau row of a basic variable: rho is the row of the basis inverse.
  void tableauRow(int slot, std::vector<double>& rho);
  // Sets nonbasic values from given primal point and pivots superbasics out (crossover push).
  Status pushFrom(const std::vector<double>& x, const std::vector<double>& activity, const SimplexOptions& o);
  // Direction of basic variables for a unit change in variable j.
  void column(int j, std::vector<double>& out);
  // Cost replacement, used by heuristics.
  void setCost(const std::vector<double>& c);
  int rows() const { return m_; }
  int cols() const { return n_; }
  double lower(int j) const { return lo_[j]; }
  double upper(int j) const { return hi_[j]; }

 private:
  void refactor();
  void computePrimals();
  void computeDuals();
  void placeNonbasic(int j);
  void loadColumn(int j, SVec& v) const;
  void priceRow(const SVec& rho, std::vector<double>& alpha, std::vector<int>& nz);
  double infeasibility(int j, double tol) const;
  double sumInfeasibility(double tol) const;
  bool dualFeasible(double tol) const;
  void makeDualFeasible(double tol);
  void perturbCosts();
  void restoreCosts();
  void perturbBounds();
  void restoreBounds();
  Status dualLoop(const SimplexOptions& o);
  Status primalLoop(const SimplexOptions& o);
  int choosePrimal(const SimplexOptions& o, bool phase1, const std::vector<double>& d);
  bool farkasOk(std::vector<double>& y) const;
  double rnd();

  const LpData* d_ = nullptr;
  int n_ = 0, m_ = 0, N_ = 0;
  std::vector<double> lo_, hi_, cost_;      // working copies, possibly perturbed
  std::vector<double> lo0_, hi0_, cost0_;   // the true ones
  std::vector<double> x_, dj_, y_;
  std::vector<At> at_;
  std::vector<int> head_;     // slot -> variable
  std::vector<int> slotOf_;   // variable -> slot or -1
  std::vector<double> dse_;   // dual steepest edge weights by slot
  std::vector<double> devex_;
  bool dseValid_ = false;
  bool factored_ = false;
  bool costsChanged_ = false, boundsChanged_ = false;
  Lu lu_;
  SVec rho_, col_, tau_, flip_, work_;
  std::vector<double> farkas_, ray_;
  long iter_ = 0;
  uint64_t seed_ = 0x9E3779B97F4A7C15ULL;
};

}  // namespace fg
