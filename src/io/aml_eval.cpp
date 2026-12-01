#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "io/aml.hpp"

namespace fg::aml {

namespace {

constexpr size_t kMaxMembers = 2'000'000;

struct Value {
  bool sym = false;
  Rational num;
  std::string text;
  std::string show() const { return sym ? text : num.str(); }
  friend bool operator<(const Value& a, const Value& b) {
    if (a.sym != b.sym) return !a.sym;
    return a.sym ? a.text < b.text : a.num < b.num;
  }
  friend bool operator==(const Value& a, const Value& b) { return !(a < b) && !(b < a); }
};
using Key = std::vector<Value>;

struct Members {
  int arity = 1;
  std::vector<Key> list;
  std::set<Key> index;
  void add(Key k) {
    if (index.insert(k).second) list.push_back(std::move(k));
  }
};

struct Lin {
  Rational constant;
  std::vector<Term> terms;
  std::vector<QuadTerm> quad;
  bool isConstant() const { return terms.empty() && quad.empty(); }
};

struct ParamData {
  const Decl* decl;
  int arity = 0;
  std::map<Key, Value> values;
};
struct VarData {
  int arity = 0;
  std::map<Key, int> cols;
};

std::string subscript(const Key& k) {
  if (k.empty()) return "";
  std::string s = "[";
  for (size_t i = 0; i < k.size(); ++i) s += (i ? "," : "") + k[i].show();
  return s + "]";
}

[[noreturn]] void failAt(int line, int column, const std::string& m) { throw ParseError(line, column, m); }
[[noreturn]] void failAt(const Expr& e, const std::string& m) { throw ParseError(e.line, e.column, m); }

size_t editDistance(const std::string& a, const std::string& b) {
  std::vector<size_t> row(b.size() + 1);
  for (size_t j = 0; j <= b.size(); ++j) row[j] = j;
  for (size_t i = 1; i <= a.size(); ++i) {
    size_t diag = row[0];
    row[0] = i;
    for (size_t j = 1; j <= b.size(); ++j) {
      size_t t = row[j];
      row[j] = std::min({row[j] + 1, row[j - 1] + 1, diag + (a[i - 1] != b[j - 1])});
      diag = t;
    }
  }
  return row[b.size()];
}

class Evaluator {
 public:
  Model run(const std::vector<Decl>& decls) {
    cur_ = &m_.problem;
    vars_.emplace_back();
    bool objective = false;
    for (auto& d : decls) {
      if (d.kind == Decl::Objective) {
        if (objective) failAt(d.line, d.column, "a model has only one objective");
        objective = true;
      }
      declare(d);
    }
    if (!objective && m_.generators.empty()) m_.problem.objName = "feasibility";
    return std::move(m_);
  }

 private:
  using Env = std::vector<std::pair<std::string, Value>>;

  void fresh(const Decl& d) {
    if (!names_.insert(d.name).second) failAt(d.line, d.column, "'" + d.name + "' is already declared");
  }

  void declare(const Decl& d) {
    switch (d.kind) {
      case Decl::Set:
        fresh(d);
        sets_[d.name] = evalSet(*d.value);
        break;
      case Decl::Param: param(d); break;
      case Decl::Var: variable(d); break;
      case Decl::Objective: {
        fresh(d);
        Lin l = eval(*d.value);
        m_.problem.maximize = d.maximize;
        m_.problem.objName = d.name;
        m_.problem.offset = l.constant;
        for (auto& t : l.terms) m_.problem.cols[t.col].cost += t.v;
        m_.problem.quad = std::move(l.quad);
        break;
      }
      case Decl::Constraint: constraint(d); break;
      case Decl::Lazy: lazy(d); break;
      case Decl::Generate: generate(d); break;
    }
  }

  // Calls f for every member of the indexing, with the environment extended.
  template <class F>
  void iterate(const Indexing& ix, F f) {
    Key key;
    iterateFrom(ix, 0, key, f);
  }
  template <class F>
  void iterateFrom(const Indexing& ix, size_t part, Key& key, F& f) {
    if (part == ix.parts.size()) {
      if (ix.cond && !truth(*ix.cond)) return;
      f(key);
      return;
    }
    auto& b = ix.parts[part];
    Members local;
    const Members* set = named(*b.set);
    if (!set) {
      local = evalSet(*b.set);
      set = &local;
    }
    if (!b.names.empty() && static_cast<int>(b.names.size()) != set->arity)
      failAt(b.line, b.column, "the set has members of size " + std::to_string(set->arity) + " but " +
                                   std::to_string(b.names.size()) + " index names are given");
    for (size_t t = 0; t < set->list.size(); ++t) {
      const Key& k = set->list[t];
      if (++work_ > 50'000'000) failAt(b.line, b.column, "the model is too large to expand");
      for (size_t i = 0; i < b.names.size(); ++i) env_.push_back({b.names[i], k[i]});
      key.insert(key.end(), k.begin(), k.end());
      iterateFrom(ix, part + 1, key, f);
      key.resize(key.size() - k.size());
      env_.resize(env_.size() - b.names.size());
    }
  }

  const Members* named(const Expr& e) {
    if (e.kind != K::Ref || !e.kids.empty()) return nullptr;
    auto it = sets_.find(e.text);
    return it == sets_.end() ? nullptr : &it->second;
  }

  Members evalSet(const Expr& e) {
    Members m;
    switch (e.kind) {
      case K::Ref: {
        auto it = sets_.find(e.text);
        if (it == sets_.end()) unknown(e, "set");
        if (!e.kids.empty()) failAt(e, "sets have no subscripts");
        return it->second;
      }
      case K::Range: {
        Rational a = number(*e.kids[0]), b = number(*e.kids[1]);
        Rational step = e.kids.size() > 2 ? number(*e.kids[2]) : Rational(1);
        if (step.sign() <= 0) failAt(e, "the step of a range must be positive");
        if ((b - a) / step > Rational(static_cast<long long>(kMaxMembers))) failAt(e, "the range is too long");
        for (Rational v = a; v <= b; v += step) m.add({Value{false, v, {}}});
        return m;
      }
      case K::SetList: {
        bool first = true;
        for (auto& k : e.kids) {
          Key key;
          if (k->kind == K::Tuple)
            for (auto& q : k->kids) key.push_back(value(*q));
          else key.push_back(value(*k));
          if (first) m.arity = static_cast<int>(key.size());
          else if (m.arity != static_cast<int>(key.size())) failAt(*k, "set members differ in size");
          first = false;
          m.add(std::move(key));
        }
        return m;
      }
      case K::SetBuild: {
        bool first = true;
        iterate(e.idx, [&](const Key& k) {
          if (first) m.arity = static_cast<int>(k.size());
          first = false;
          m.add(k);
        });
        if (first) {
          m.arity = 0;
          for (auto& p : e.idx.parts) m.arity += p.names.empty() ? 1 : static_cast<int>(p.names.size());
        }
        return m;
      }
      case K::Union: case K::Inter: case K::Diff: {
        Members a = evalSet(*e.kids[0]), b = evalSet(*e.kids[1]);
        if (a.arity != b.arity && !a.list.empty() && !b.list.empty()) failAt(e, "the sets have members of different size");
        m.arity = a.list.empty() ? b.arity : a.arity;
        for (auto& k : a.list)
          if (e.kind == K::Union || (e.kind == K::Inter) == (b.index.count(k) > 0)) m.add(k);
        if (e.kind == K::Union)
          for (auto& k : b.list) m.add(k);
        return m;
      }
      default: failAt(e, "expected a set");
    }
  }

  [[noreturn]] void unknown(const Expr& e, const char* what) {
    std::string best;
    size_t bd = 3;
    auto look = [&](const std::string& s) {
      size_t d = editDistance(s, e.text);
      if (d < bd && d < s.size()) {
        bd = d;
        best = s;
      }
    };
    for (auto& n : names_) look(n);
    for (auto& [n, v] : env_) look(n);
    failAt(e, std::string("unknown ") + what + " '" + e.text + "'" + (best.empty() ? "" : ", did you mean '" + best + "'?"));
  }

  Value value(const Expr& e) {
    if (e.kind == K::Str) return {true, {}, e.text};
    if (e.kind == K::Ref) {
      if (e.kids.empty())
        for (size_t i = env_.size(); i-- > 0;)
          if (env_[i].first == e.text) return env_[i].second;
      auto it = params_.find(e.text);
      if (it != params_.end()) return paramValue(e, it->second);
      if (!e.kids.empty() || isVar(e.text)) {
        Lin l = eval(e);
        failAt(e, "'" + e.text + "' is a variable; a constant is needed here");
      }
      unknown(e, "name");
    }
    Lin l = eval(e);
    if (!l.isConstant()) failAt(e, "a constant is needed here, but the expression contains variables");
    return {false, l.constant, {}};
  }

  Rational number(const Expr& e) {
    Value v = value(e);
    if (v.sym) failAt(e, "a number is needed here, found the symbol '" + v.text + "'");
    return v.num;
  }

  bool truth(const Expr& e) {
    switch (e.kind) {
      case K::And: return truth(*e.kids[0]) && truth(*e.kids[1]);
      case K::Or: return truth(*e.kids[0]) || truth(*e.kids[1]);
      case K::Not: return !truth(*e.kids[0]);
      case K::In: {
        Key k;
        if (e.kids[0]->kind == K::Tuple)
          for (auto& q : e.kids[0]->kids) k.push_back(value(*q));
        else k.push_back(value(*e.kids[0]));
        const Members* s = named(*e.kids[1]);
        return s ? s->index.count(k) > 0 : evalSet(*e.kids[1]).index.count(k) > 0;
      }
      default: break;
    }
    Value a = value(*e.kids[0]), b = value(*e.kids[1]);
    if (a.sym != b.sym && e.kind != K::Eq && e.kind != K::Ne) failAt(e, "cannot order a number and a symbol");
    switch (e.kind) {
      case K::Lt: return a < b;
      case K::Le: return !(b < a);
      case K::Eq: return a == b;
      case K::Ne: return !(a == b);
      case K::Ge: return !(a < b);
      case K::Gt: return b < a;
      default: failAt(e, "expected a condition");
    }
  }

  Key subscripts(const Expr& e) {
    Key k;
    for (auto& s : e.kids) k.push_back(value(*s));
    return k;
  }

  Value paramValue(const Expr& e, ParamData& p) {
    Key k = subscripts(e);
    if (static_cast<int>(k.size()) != p.arity)
      failAt(e, "'" + e.text + "' needs " + std::to_string(p.arity) + " subscripts, found " + std::to_string(k.size()));
    auto it = p.values.find(k);
    if (it != p.values.end()) return it->second;
    if (p.decl->fallback) return value(*p.decl->fallback);
    failAt(e, "'" + e.text + subscript(k) + "' has no value");
  }

  bool isVar(const std::string& n) const {
    for (auto& s : vars_)
      if (s.count(n)) return true;
    return false;
  }

  void accumulate(Lin& out, Lin&& in, const Rational& scale) {
    if (scale.isZero()) return;
    out.constant += in.constant * scale;
    for (auto& t : in.terms) out.terms.push_back({t.col, t.v * scale});
    for (auto& q : in.quad) out.quad.push_back({q.i, q.j, q.v * scale});
  }

  static void compact(Lin& l) {
    Problem::normalise(l.terms);
    std::map<std::pair<int, int>, Rational> q;
    for (auto& t : l.quad) q[{std::min(t.i, t.j), std::max(t.i, t.j)}] += t.v;
    l.quad.clear();
    for (auto& [k, v] : q)
      if (!v.isZero()) l.quad.push_back({k.first, k.second, v});
  }

  Lin eval(const Expr& e) {
    Lin l;
    switch (e.kind) {
      case K::Num: l.constant = e.num; return l;
      case K::Generated: return l;
      case K::Ref: return reference(e);
      case K::Add: case K::Sub:
        l = eval(*e.kids[0]);
        accumulate(l, eval(*e.kids[1]), Rational(e.kind == K::Add ? 1 : -1));
        compact(l);
        return l;
      case K::Neg:
        accumulate(l, eval(*e.kids[0]), Rational(-1));
        return l;
      case K::Mul: return multiply(e, eval(*e.kids[0]), eval(*e.kids[1]));
      case K::Div: {
        Rational d = number(*e.kids[1]);
        if (d.isZero()) failAt(e, "division by zero");
        accumulate(l, eval(*e.kids[0]), d.inverse());
        return l;
      }
      case K::Pow: {
        Rational p = number(*e.kids[1]);
        if (!p.isInteger() || p.abs() > Rational(200)) failAt(e, "the exponent must be an integer between -200 and 200");
        int k = static_cast<int>(p.num().toInt64());
        Lin base = eval(*e.kids[0]);
        if (!base.isConstant()) {
          if (k != 2) failAt(e, "a variable can only be squared");
          Lin copy = base;
          return multiply(e, std::move(base), std::move(copy));
        }
        if (base.constant.isZero() && k < 0) failAt(e, "division by zero");
        Rational b = k < 0 ? base.constant.inverse() : base.constant;
        if (b.bits() * static_cast<size_t>(std::abs(k)) > 20000) failAt(e, "the power is too large");
        l.constant = Rational(1);
        for (int i = 0; i < std::abs(k); ++i) l.constant *= b;
        return l;
      }
      case K::Sum:
        iterate(e.idx, [&](const Key&) { accumulate(l, eval(*e.kids[0]), Rational(1)); });
        compact(l);
        return l;
      case K::Prod:
        l.constant = Rational(1);
        iterate(e.idx, [&](const Key&) { l.constant *= number(*e.kids[0]); });
        return l;
      case K::MinOver: case K::MaxOver: {
        bool any = false;
        iterate(e.idx, [&](const Key&) {
          Rational v = number(*e.kids[0]);
          if (!any || (e.kind == K::MinOver ? v < l.constant : v > l.constant)) l.constant = v;
          any = true;
        });
        if (!any) failAt(e, "min or max over an empty set");
        return l;
      }
      case K::If: return eval(*e.kids[truth(*e.kids[0]) ? 1 : 2]);
      case K::Call: l.constant = call(e); return l;
      case K::Str: failAt(e, "a number is needed here, found the symbol '" + e.text + "'");
      default: failAt(e, "a number is needed here");
    }
  }

  Lin multiply(const Expr& e, Lin a, Lin b) {
    Lin l;
    if (a.isConstant()) {
      accumulate(l, std::move(b), a.constant);
      return l;
    }
    if (b.isConstant()) {
      accumulate(l, std::move(a), b.constant);
      return l;
    }
    if (!a.quad.empty() || !b.quad.empty()) failAt(e, "products of more than two variables are not supported");
    l.constant = a.constant * b.constant;
    for (auto& t : a.terms) l.terms.push_back({t.col, t.v * b.constant});
    for (auto& t : b.terms) l.terms.push_back({t.col, t.v * a.constant});
    for (auto& s : a.terms)
      for (auto& t : b.terms) l.quad.push_back({std::min(s.col, t.col), std::max(s.col, t.col), s.v * t.v});
    compact(l);
    return l;
  }

  Rational call(const Expr& e) {
    auto need = [&](size_t n) {
      if (e.kids.size() != n) failAt(e, e.text + " takes " + std::to_string(n) + (n == 1 ? " argument" : " arguments"));
    };
    if (e.text == "card") {
      need(1);
      return Rational(static_cast<long long>(evalSet(*e.kids[0]).list.size()));
    }
    if (e.text == "min" || e.text == "max") {
      Rational best = number(*e.kids[0]);
      for (size_t i = 1; i < e.kids.size(); ++i) {
        Rational v = number(*e.kids[i]);
        if (e.text == "min" ? v < best : v > best) best = v;
      }
      return best;
    }
    if (e.text == "mod") {
      Rational a = number(*e.kids[0]), b = number(*e.kids[1]);
      if (b.isZero()) failAt(e, "mod by zero");
      return a - b * (a / b).floor();
    }
    need(1);
    Rational a = number(*e.kids[0]);
    if (e.text == "abs") return a.abs();
    if (e.text == "floor") return a.floor();
    if (e.text == "ceil") return a.ceil();
    if (e.text == "round") return (a + Rational::ratio(1, 2)).floor();
    // sqrt: rounded down to twelve decimals, so that the model stays rational.
    if (a.sign() < 0) failAt(e, "square root of a negative number");
    BigInt scale = BigInt::pow10(24);
    BigInt s = BigInt::isqrt(BigInt::floorDiv(a.num() * scale, a.den()));
    return Rational(s, BigInt::pow10(12));
  }

  Lin reference(const Expr& e) {
    Lin l;
    if (e.kids.empty())
      for (size_t i = env_.size(); i-- > 0;)
        if (env_[i].first == e.text) {
          if (env_[i].second.sym) failAt(e, "'" + e.text + "' is the symbol " + env_[i].second.text + ", not a number");
          l.constant = env_[i].second.num;
          return l;
        }
    auto p = params_.find(e.text);
    if (p != params_.end()) {
      Value v = paramValue(e, p->second);
      if (v.sym) failAt(e, "'" + e.text + "' is the symbol " + v.text + ", not a number");
      l.constant = v.num;
      return l;
    }
    for (size_t s = vars_.size(); s-- > 0;) {
      auto it = vars_[s].find(e.text);
      if (it == vars_[s].end()) continue;
      if (s + 1 != vars_.size()) failAt(e, "'" + e.text + "' belongs to the outer model and cannot be used in pricing");
      Key k = subscripts(e);
      if (static_cast<int>(k.size()) != it->second.arity)
        failAt(e, "'" + e.text + "' needs " + std::to_string(it->second.arity) + " subscripts, found " + std::to_string(k.size()));
      auto c = it->second.cols.find(k);
      if (c == it->second.cols.end()) failAt(e, "there is no variable " + e.text + subscript(k));
      l.terms.push_back({c->second, Rational(1)});
      return l;
    }
    unknown(e, "name");
  }

  Value literal(const Token& t) {
    if (t.kind == T::Number) {
      try {
        return {false, Rational::parse(t.text), {}};
      } catch (const std::invalid_argument& x) {
        failAt(t.line, t.column, x.what());
      }
    }
    return {true, {}, std::string(t.text)};
  }

  void param(const Decl& d) {
    fresh(d);
    ParamData p;
    p.decl = &d;
    std::set<Key> allowed;
    if (!d.idx.empty()) {
      iterate(d.idx, [&](const Key& k) {
        allowed.insert(k);
        p.arity = static_cast<int>(k.size());
      });
      if (allowed.empty()) {
        for (auto& part : d.idx.parts) p.arity += part.names.empty() ? evalSet(*part.set).arity : static_cast<int>(part.names.size());
      }
    }
    if (d.value && d.idx.empty()) {
      p.values[{}] = value(*d.value);
    } else if (d.value) {
      iterate(d.idx, [&](const Key& k) { p.values[k] = value(*d.value); });
    }
    for (auto& [keys, v] : d.data) {
      Key k;
      for (auto& t : keys) k.push_back(literal(t));
      const Token& at = keys[0];
      if (static_cast<int>(k.size()) != p.arity)
        failAt(at.line, at.column, "'" + d.name + "' needs " + std::to_string(p.arity) + " subscripts, found " + std::to_string(k.size()));
      if (!allowed.count(k)) failAt(at.line, at.column, d.name + subscript(k) + " is outside the index set");
      if (!p.values.emplace(k, literal(v)).second) failAt(at.line, at.column, d.name + subscript(k) + " is given twice");
    }
    if (!d.value && !d.hasData && !d.fallback) failAt(d.line, d.column, "parameter '" + d.name + "' has no value");
    params_.emplace(d.name, std::move(p));
  }

  void variable(const Decl& d) {
    fresh(d);
    VarData v;
    for (auto& part : d.idx.parts) v.arity += part.names.empty() ? evalSet(*part.set).arity : static_cast<int>(part.names.size());
    auto add = [&](const Key& k) {
      // A variable without stated bounds is nonnegative unless declared free.
      Bound lo = Rational(0), hi;
      if (d.fallback) lo.reset();
      if (d.binary) hi = Rational(1);
      if (d.lo) lo = number(*d.lo);
      if (d.hi) hi = number(*d.hi);
      if (v.cols.count(k)) failAt(d.line, d.column, "variable " + d.name + subscript(k) + " is declared twice");
      v.cols[k] = cur_->addCol(d.name + subscript(k), Rational(), lo, hi, d.integer);
      if (cur_->cols.size() > kMaxMembers) failAt(d.line, d.column, "too many variables");
    };
    if (d.idx.empty()) add({});
    else iterate(d.idx, add);
    vars_.back().emplace(d.name, std::move(v));
  }

  void constraint(const Decl& d) {
    fresh(d);
    bool inGen = vars_.size() > 1;
    auto add = [&](const Key& k) {
      Lin a = eval(*d.left), b = eval(*d.mid);
      Bound lo, hi;
      std::vector<Term> terms;
      if (d.right) {
        Lin c = eval(*d.right);
        if (!a.isConstant() || !c.isConstant()) failAt(d.line, d.column, "the outer sides of a range must be constant");
        lo = a.constant - b.constant;
        hi = c.constant - b.constant;
        if (d.rel1 == ">=") std::swap(lo, hi);
        terms = std::move(b.terms);
        if (!b.quad.empty()) failAt(d.line, d.column, "constraint " + d.name + subscript(k) + " is not linear");
      } else {
        accumulate(a, std::move(b), Rational(-1));
        compact(a);
        if (!a.quad.empty()) failAt(d.line, d.column, "constraint " + d.name + subscript(k) + " is not linear");
        if (d.rel1 != "<=") lo = -a.constant;
        if (d.rel1 != ">=") hi = -a.constant;
        terms = std::move(a.terms);
      }
      if (terms.empty()) {
        bool holds = !(lo && lo->sign() > 0) && !(hi && hi->sign() < 0);
        if (!usesGenerated(*d.left) && !usesGenerated(*d.mid)) {
          if (holds) return;
          failAt(d.line, d.column, "constraint " + d.name + subscript(k) + " has no variables and is false");
        }
      }
      int r = cur_->addRow(d.name + subscript(k), lo, hi, std::move(terms));
      if (!inGen) rows_[d.name][k] = r;
    };
    if (d.idx.empty()) add({});
    else iterate(d.idx, add);
    if (!inGen) rows_[d.name];
  }

  static bool usesGenerated(const Expr& e) {
    if (e.kind == K::Generated) return true;
    return std::any_of(e.kids.begin(), e.kids.end(), [](const ExprP& k) { return usesGenerated(*k); });
  }

  void lazy(const Decl& d) {
    auto s = sets_.find(d.over);
    if (s == sets_.end()) failAt(d.line, d.column, "unknown set '" + d.over + "'");
    auto v = vars_.back().find(d.with);
    if (v == vars_.back().end()) failAt(d.line, d.column, "unknown variable '" + d.with + "'");
    if (v->second.arity != 2 || s->second.arity != 1)
      failAt(d.line, d.column, "a tour needs a variable with two subscripts over a set of single members");
    LazyTour t;
    std::map<Value, int> id;
    for (auto& k : s->second.list) {
      id[k[0]] = static_cast<int>(t.nodes.size());
      t.nodes.push_back(k[0].show());
    }
    for (auto& [k, col] : v->second.cols) {
      if (!id.count(k[0]) || !id.count(k[1]) || k[0] == k[1])
        failAt(d.line, d.column, d.with + subscript(k) + " is not an edge of the set " + d.over);
      t.edges.push_back({id[k[0]], id[k[1]], col});
    }
    m_.tours.push_back(std::move(t));
  }

  void generate(const Decl& d) {
    fresh(d);
    Generator g;
    g.name = d.name;
    g.integer = d.integer;
    g.pricing.name = d.name;
    cur_ = &g.pricing;
    vars_.emplace_back();
    for (auto& b : d.body) declare(b);
    Lin c = eval(*d.value);
    if (!c.quad.empty()) failAt(d.line, d.column, "the cost must be linear");
    g.cost = std::move(c.terms);
    g.costConstant = c.constant;
    std::map<int, size_t> seen;
    for (auto& en : d.enters) {
      auto r = rows_.find(en.row);
      if (r == rows_.end()) failAt(en.line, en.column, "unknown constraint '" + en.row + "'");
      auto add = [&](const Key& ik) {
        Key k;
        for (auto& s : en.subs) k.push_back(value(*s));
        if (en.subs.empty()) k = ik;
        auto it = r->second.find(k);
        if (it == r->second.end()) failAt(en.line, en.column, "there is no constraint " + en.row + subscript(k));
        Lin v = eval(*en.value);
        if (!v.quad.empty()) failAt(en.line, en.column, "the coefficient must be linear");
        if (!seen.emplace(it->second, g.entries.size()).second)
          failAt(en.line, en.column, "columns enter " + en.row + subscript(k) + " twice");
        g.entries.push_back({it->second, std::move(v.terms), v.constant});
      };
      if (en.idx.empty()) add({});
      else iterate(en.idx, add);
    }
    if (g.entries.empty()) failAt(d.line, d.column, "generated columns enter no constraint");
    vars_.pop_back();
    cur_ = &m_.problem;
    m_.generators.push_back(std::move(g));
  }

  Model m_;
  Problem* cur_ = nullptr;
  std::set<std::string> names_;
  std::map<std::string, Members> sets_;
  std::map<std::string, ParamData> params_;
  std::vector<std::map<std::string, VarData>> vars_;
  std::map<std::string, std::map<Key, int>> rows_;
  Env env_;
  size_t work_ = 0;
};

}  // namespace

Model evaluate(const std::vector<Decl>& decls) { return Evaluator().run(decls); }

}  // namespace fg::aml
