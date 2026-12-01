// The modelling language: sets, parameters, indexed variables and constraints, sums, lazy subtour
// constraints and column generation. Everything is evaluated in rational arithmetic.
#pragma once
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "io/formats.hpp"

namespace fg {

// Edge variables of an undirected graph whose solution must be one connected tour.
struct LazyTour {
  std::vector<std::string> nodes;
  struct Edge {
    int u, v, col;
  };
  std::vector<Edge> edges;
};

// A family of columns priced by a subproblem.
struct Generator {
  std::string name;
  bool integer = false;
  Problem pricing;                          // feasible set; its objective is set from the duals
  std::vector<Term> cost;                   // cost of the new column, linear in the pricing variables
  Rational costConstant;
  struct Entry {
    int row;                                // master row
    std::vector<Term> terms;                // coefficient, linear in the pricing variables
    Rational constant;
  };
  std::vector<Entry> entries;
};

struct Model {
  Problem problem;
  std::vector<LazyTour> tours;
  std::vector<Generator> generators;
};

Model readModel(std::string_view text);

namespace aml {

enum class T { End, Name, Number, String, Punct };
struct Token {
  T kind;
  std::string_view text;
  int line, column;
};
std::vector<Token> lex(std::string_view text);

struct Expr;
using ExprP = std::unique_ptr<Expr>;

struct Binding {
  std::vector<std::string> names;  // empty when only the set is given
  ExprP set;
  int line, column;
};
struct Indexing {
  std::vector<Binding> parts;
  ExprP cond;
  bool empty() const { return parts.empty(); }
};

enum class K {
  Num, Str, Ref,           // literal, name with optional subscripts (kids)
  Add, Sub, Mul, Div, Pow, Neg,
  Sum, Prod, MinOver, MaxOver,
  Call,                    // function in text
  If,                      // cond, then, else
  Lt, Le, Eq, Ne, Ge, Gt, And, Or, Not, In,
  Range,                   // from, to, step
  SetList,                 // {a, b, (c, d)}
  SetBuild,                // {i in S, j in T: cond}
  Tuple, Union, Inter, Diff, Generated
};

struct Expr {
  K kind;
  int line, column;
  std::string text;
  Rational num;
  std::vector<ExprP> kids;
  Indexing idx;
};

struct Decl {
  enum Kind { Set, Param, Var, Objective, Constraint, Lazy, Generate } kind;
  int line, column;
  std::string name;
  Indexing idx;
  // Set: value. Param: value (computed), fallback (default) or data. Var: lo, hi, flags.
  ExprP value, fallback, lo, hi;
  bool hasData = false;
  std::vector<std::pair<std::vector<Token>, Token>> data;  // keys, value
  bool integer = false, binary = false, maximize = false;
  // Constraint: a rel1 b [rel2 c]
  ExprP left, mid, right;
  std::string rel1, rel2;
  std::string over, with;  // Lazy
  std::vector<Decl> body;  // Generate
  struct Enter {
    std::string row;
    Indexing idx;
    std::vector<ExprP> subs;
    ExprP value;
    int line, column;
  };
  std::vector<Enter> enters;
};

std::vector<Decl> parse(const std::vector<Token>& tokens);
Model evaluate(const std::vector<Decl>& decls);

}  // namespace aml
}  // namespace fg
