// Derivations in the style of VIPR: linear combination, rounding, assumption and unsplitting.
// Every derived constraint is computed here from its parents, never asserted.
#pragma once
#include <string>
#include <utility>
#include <vector>

#include "model/problem.hpp"

namespace fg {

enum class Sense : char { Le = 'L', Ge = 'G', Eq = 'E' };

struct Derived {
  enum Kind { Given, Lin, Rnd, Asm, Uns, Sol } kind = Given;
  std::vector<Term> terms;
  Sense sense = Sense::Ge;
  Rational rhs;
  std::vector<std::pair<int, Rational>> parents;  // Lin, Rnd
  int a = -1, la = -1, b = -1, lb = -1;            // Uns
  std::string name;
};

using Multipliers = std::vector<std::pair<int, Rational>>;

class ProofLog {
 public:
  explicit ProofLog(const Problem& p);

  int given(std::string name, std::vector<Term> terms, Sense s, Rational rhs);
  int addRow(const Row& r, int& idLo, int& idHi);  // a model row: one or two constraints
  // Combination with result sense Ge (or Le). Multipliers must respect the senses of the parents.
  int lin(const Multipliers& m, Sense s = Sense::Ge);
  // As lin, then the right-hand side is rounded; -1 unless the coefficients are integral.
  int rnd(const Multipliers& m, Sense s = Sense::Ge);
  // A constraint with a weaker right-hand side than item id (same terms and sense).
  int weaken(int id, const Rational& rhs);
  // Two complementary assumptions on an integral form: terms <= k and terms >= k + 1.
  std::pair<int, int> split(const std::vector<Term>& terms, const Rational& k);
  // Both items hold under the matching assumption; the result has the terms of target.
  int unsplit(int a, int la, int b, int lb, const std::vector<Term>& terms, Sense s, const Rational& rhs);

  const Derived& at(int id) const { return items_[id]; }
  int size() const { return static_cast<int>(items_.size()); }
  bool isAbsurd(int id) const;
  // Drops items created after a mark, for attempts that came to nothing.
  void rollback(int mark) { items_.resize(static_cast<size_t>(mark)); }

  int loId(int j) const { return lo_[j]; }  // -1 when infinite
  int hiId(int j) const { return hi_[j]; }
  const Bound& loOf(int j) const { return loVal_[j]; }
  const Bound& hiOf(int j) const { return hiVal_[j]; }
  // Replaces a global bound by a derived, stronger one.
  void tightenLo(int j, int id);
  void tightenHi(int j, int id);

  // Text of the certificate. final is the closing item; solutions are listed under SOL.
  std::string write(int finalId, const std::vector<Rational>* solution, const Rational* objective, size_t* lines) const;

 private:
  bool combine(const Multipliers& m, Sense s, Derived& out) const;
  const Problem& p_;
  std::vector<Derived> items_;
  std::vector<int> lo_, hi_;
  std::vector<Bound> loVal_, hiVal_;
};

}  // namespace fg
