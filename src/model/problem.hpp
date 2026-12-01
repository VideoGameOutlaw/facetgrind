// The optimisation problem, held exactly. Floating point code works on an LpData copy.
#pragma once
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "num/rational.hpp"

namespace fg {

struct Term {
  int col;
  Rational v;
};

struct Column {
  std::string name;
  Rational cost;
  Bound lo = Rational(0), hi;
  bool integer = false;
};

struct Row {
  std::string name;
  Bound lo, hi;
  std::vector<Term> terms;  // sorted by column, no zeros, no duplicates
};

struct QuadTerm {
  int i, j;  // i <= j
  Rational v;  // objective contains v * x_i * x_j
};

struct Problem {
  std::string name = "problem";
  std::string objName = "obj";
  bool maximize = false;
  Rational offset;
  std::vector<Column> cols;
  std::vector<Row> rows;
  std::vector<QuadTerm> quad;

  int addCol(std::string colName, Rational cost, Bound lo, Bound hi, bool integer);
  // Merges duplicate columns and drops zeros.
  int addRow(std::string rowName, Bound lo, Bound hi, std::vector<Term> terms);
  static void normalise(std::vector<Term>& terms);
  bool hasIntegers() const;
  size_t nonzeros() const;
  Rational objective(const std::vector<Rational>& x) const;
  // Empty string when x satisfies every row, bound and integrality requirement exactly.
  std::string violation(const std::vector<Rational>& x) const;
};

constexpr double kInf = 1e300;

// Column-compressed floating point copy in minimisation form.
struct LpData {
  int n = 0, m = 0;
  std::vector<double> cost, lo, hi, rlo, rhi;
  std::vector<int> start, index;
  std::vector<double> value;
  std::vector<int> rstart, rindex;  // row-wise copy
  std::vector<double> rvalue;
  double offset = 0;
  bool negated = false;  // objective was a maximisation

  static LpData from(const Problem& p);
  void buildRows();
  // Appends a row (used for cuts). Call buildRows afterwards.
  static void appendRows(LpData& d, const std::vector<std::vector<std::pair<int, double>>>& rows,
                         const std::vector<double>& lo, const std::vector<double>& hi);
};

}  // namespace fg
