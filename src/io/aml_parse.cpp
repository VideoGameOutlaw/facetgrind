#include <cctype>

#include "io/aml.hpp"

namespace fg::aml {

std::vector<Token> lex(std::string_view t) {
  std::vector<Token> out;
  int line = 1;
  size_t i = 0, ls = 0;
  auto col = [&] { return static_cast<int>(i - ls) + 1; };
  while (i < t.size()) {
    char c = t[i], d = i + 1 < t.size() ? t[i + 1] : '\0';
    auto uc = static_cast<unsigned char>(c);
    if (c == '\n') {
      ++line;
      ls = ++i;
    } else if (std::isspace(uc)) {
      ++i;
    } else if (c == '#') {
      while (i < t.size() && t[i] != '\n') ++i;
    } else if (std::isdigit(uc) || (c == '.' && std::isdigit(static_cast<unsigned char>(d)))) {
      size_t k = i;
      while (k < t.size() && std::isdigit(static_cast<unsigned char>(t[k]))) ++k;
      // "1..5" is a range, not a number with two dots.
      if (k < t.size() && t[k] == '.' && !(k + 1 < t.size() && t[k + 1] == '.')) {
        ++k;
        while (k < t.size() && std::isdigit(static_cast<unsigned char>(t[k]))) ++k;
      }
      if (k < t.size() && (t[k] == 'e' || t[k] == 'E')) {
        size_t s = k + 1;
        if (s < t.size() && (t[s] == '+' || t[s] == '-')) ++s;
        if (s < t.size() && std::isdigit(static_cast<unsigned char>(t[s]))) {
          while (s < t.size() && std::isdigit(static_cast<unsigned char>(t[s]))) ++s;
          k = s;
        }
      }
      out.push_back({T::Number, t.substr(i, k - i), line, col()});
      i = k;
    } else if (std::isalpha(uc) || c == '_') {
      size_t k = i;
      while (k < t.size() && (std::isalnum(static_cast<unsigned char>(t[k])) || t[k] == '_')) ++k;
      out.push_back({T::Name, t.substr(i, k - i), line, col()});
      i = k;
    } else if (c == '"' || c == '\'') {
      size_t k = i + 1;
      while (k < t.size() && t[k] != c && t[k] != '\n') ++k;
      if (k >= t.size() || t[k] != c) throw ParseError(line, col(), "string is not closed");
      out.push_back({T::String, t.substr(i + 1, k - i - 1), line, col()});
      i = k + 1;
    } else {
      size_t len = 1;
      std::string_view two = t.substr(i, 2);
      for (const char* p : {":=", "<=", ">=", "!=", "==", "<>", ".."})
        if (two == p) len = 2;
      if (len == 1 && std::string_view("{}[]()+-*/^=<>:;,").find(c) == std::string_view::npos)
        throw ParseError(line, col(), std::string("unexpected character '") + c + "'");
      out.push_back({T::Punct, t.substr(i, len), line, col()});
      i += len;
    }
  }
  out.push_back({T::End, "", line, col()});
  return out;
}

namespace {

class Parser {
 public:
  explicit Parser(const std::vector<Token>& t) : t_(t) {}

  std::vector<Decl> program() {
    std::vector<Decl> d;
    while (cur().kind != T::End) d.push_back(decl(false));
    return d;
  }

 private:
  const Token& cur() const { return t_[at_]; }
  const Token& peek(size_t k = 1) const { return t_[std::min(at_ + k, t_.size() - 1)]; }
  void next() {
    if (at_ + 1 < t_.size()) ++at_;
  }
  std::string show() const { return cur().kind == T::End ? "end of file" : "'" + std::string(cur().text) + "'"; }
  [[noreturn]] void fail(const std::string& m) const { throw ParseError(cur().line, cur().column, m); }
  bool is(const char* s) const { return cur().kind != T::String && cur().text == s && cur().kind != T::End; }
  bool accept(const char* s) {
    if (!is(s)) return false;
    next();
    return true;
  }
  void expect(const char* s) {
    if (!accept(s)) fail(std::string("expected '") + s + "', found " + show());
  }
  std::string name(const char* what) {
    static constexpr std::string_view reserved[] = {"set", "param", "var", "minimize", "maximize", "subject", "sum", "prod",
                                                    "in", "by", "if", "then", "else", "and", "or", "not", "union",
                                                    "inter", "diff", "lazy", "generate", "generated", "enters", "mod"};
    if (cur().kind != T::Name) fail(std::string("expected ") + what + ", found " + show());
    for (auto r : reserved)
      if (cur().text == r) fail("'" + std::string(r) + "' is a reserved word");
    std::string s(cur().text);
    next();
    return s;
  }
  ExprP make(K k, const Token& at) {
    auto e = std::make_unique<Expr>();
    e->kind = k;
    e->line = at.line;
    e->column = at.column;
    return e;
  }
  struct Depth {
    Parser& p;
    explicit Depth(Parser& q) : p(q) {
      if (++p.depth_ > 400) p.fail("expression is nested too deeply");
    }
    ~Depth() { --p.depth_; }
  };

  Decl decl(bool inGenerate) {
    Decl d;
    d.line = cur().line;
    d.column = cur().column;
    if (accept("set")) {
      d.kind = Decl::Set;
      d.name = name("a set name");
      expect(":=");
      d.value = setExpr();
      expect(";");
    } else if (accept("param")) {
      param(d);
    } else if (accept("var")) {
      variable(d);
    } else if (!inGenerate && (is("minimize") || is("maximize"))) {
      d.kind = Decl::Objective;
      d.maximize = is("maximize");
      next();
      d.name = name("an objective name");
      expect(":");
      d.value = expr();
      expect(";");
    } else if (accept("subject")) {
      if (!accept("to")) fail("expected 'subject to', found " + show());
      d.kind = Decl::Constraint;
      d.name = name("a constraint name");
      d.idx = indexing();
      expect(":");
      constraint(d);
      expect(";");
    } else if (!inGenerate && accept("lazy")) {
      d.kind = Decl::Lazy;
      if (!accept("tour")) fail("expected 'lazy tour', found " + show());
      d.with = name("a variable name");
      if (!accept("over")) fail("expected 'over', found " + show());
      d.over = name("a set name");
      expect(";");
    } else if (!inGenerate && accept("generate")) {
      generate(d);
    } else {
      fail(inGenerate ? "expected var, param, set, subject to, or enters, found " + show()
                      : "expected set, param, var, minimize, maximize, subject to, lazy or generate, found " + show());
    }
    return d;
  }

  Indexing indexing() {
    Indexing ix;
    if (!accept("{")) return ix;
    do {
      Binding b;
      b.line = cur().line;
      b.column = cur().column;
      if (cur().kind == T::Name && peek().text == "in" && peek().kind == T::Name) {
        b.names.push_back(name("an index name"));
        next();
      } else if (is("(")) {
        // (i, j) in S, or a parenthesised set
        size_t save = at_;
        next();
        bool ok = true;
        std::vector<std::string> ns;
        for (;;) {
          if (cur().kind != T::Name) {
            ok = false;
            break;
          }
          ns.emplace_back(cur().text);
          next();
          if (accept(",")) continue;
          break;
        }
        if (ok && accept(")") && cur().kind == T::Name && cur().text == "in") {
          next();
          b.names = ns;
        } else {
          at_ = save;
        }
      }
      b.set = setExpr();
      ix.parts.push_back(std::move(b));
    } while (accept(","));
    if (accept(":")) ix.cond = condition();
    expect("}");
    return ix;
  }

  void param(Decl& d) {
    d.kind = Decl::Param;
    d.name = name("a parameter name");
    d.idx = indexing();
    if (accept("default")) d.fallback = expr();
    bool dummies = false;
    for (auto& p : d.idx.parts) dummies |= !p.names.empty();
    if (!d.idx.empty() && !dummies && accept(":")) {  // table
      std::vector<Token> heads;
      while (!is(":=")) heads.push_back(key());
      if (heads.empty()) fail("the table has no column headings");
      next();
      d.hasData = true;
      while (!is(";")) {
        Token row = key();
        for (auto& h : heads) d.data.push_back({{row, h}, value()});
      }
    } else if (accept(":=")) {
      if (d.idx.empty() || dummies) {
        d.value = expr();
      } else {
        d.hasData = true;
        std::vector<Token> items;
        auto flush = [&] {
          if (items.empty()) return;
          if (items.size() < 2) fail("a data entry needs its subscripts and a value");
          Token v = items.back();
          items.pop_back();
          d.data.push_back({std::move(items), v});
          items.clear();
        };
        for (;;) {
          if (is(";") || is(",")) {
            flush();
            if (!accept(",")) break;
          } else {
            items.push_back(items.empty() ? key() : value());
          }
        }
      }
    }
    expect(";");
  }
  Token key() {
    if (cur().kind == T::Punct && !is("-") && !is("+")) fail("expected a subscript, found " + show());
    return value();
  }
  // Signed number, name or string in a data list. The sign is kept in the token text.
  Token value() {
    Token k = cur();
    if (is("-") || is("+")) {
      if (peek().kind != T::Number || peek().text.data() != k.text.data() + 1) fail("expected a number after the sign");
      k.kind = T::Number;
      k.text = std::string_view(k.text.data(), 1 + peek().text.size());
      next();
      next();
      return k;
    }
    if (cur().kind == T::Punct || cur().kind == T::End) fail("expected a value, found " + show());
    next();
    return k;
  }

  void variable(Decl& d) {
    d.kind = Decl::Var;
    d.name = name("a variable name");
    d.idx = indexing();
    while (!is(";")) {
      if (accept("integer")) d.integer = true;
      else if (accept("binary")) d.binary = d.integer = true;
      else if (accept(">=")) d.lo = sumExpr();
      else if (accept("<=")) d.hi = sumExpr();
      else if (accept("free")) d.fallback = make(K::Num, cur());
      else if (accept("=")) fail("write a fixed variable as >= v <= v");
      else if (!accept(",")) fail("expected integer, binary, free, >=, <= or ';', found " + show());
    }
    expect(";");
  }

  static bool relation(std::string_view s) { return s == "<=" || s == ">=" || s == "=" || s == "=="; }
  std::string rel() {
    if (cur().kind != T::Punct || !relation(cur().text)) fail("expected <=, >= or =, found " + show());
    std::string r(cur().text == "==" ? "=" : cur().text);
    next();
    return r;
  }
  void constraint(Decl& d) {
    d.left = sumExpr();
    d.rel1 = rel();
    d.mid = sumExpr();
    if (cur().kind == T::Punct && relation(cur().text)) {
      d.rel2 = rel();
      if (d.rel2 != d.rel1 || d.rel1 == "=") fail("a range needs two <= or two >=");
      d.right = sumExpr();
    }
  }

  void generate(Decl& d) {
    d.kind = Decl::Generate;
    d.name = name("a name for the columns");
    if (accept("integer")) d.integer = true;
    if (!accept("cost")) fail("expected 'cost', found " + show());
    d.value = sumExpr();
    expect("{");
    while (!accept("}")) {
      if (accept("enters")) {
        Decl::Enter e;
        e.line = cur().line;
        e.column = cur().column;
        e.row = name("a constraint name");
        if (accept("[")) {
          do e.subs.push_back(sumExpr());
          while (accept(","));
          expect("]");
        }
        e.idx = indexing();
        expect(":");
        e.value = sumExpr();
        expect(";");
        d.enters.push_back(std::move(e));
      } else {
        d.body.push_back(decl(true));
      }
    }
  }

  // ---- sets
  ExprP setExpr() {
    Depth guard(*this);
    ExprP a = setPrimary();
    while (is("union") || is("inter") || is("diff")) {
      Token op = cur();
      next();
      auto e = make(op.text == "union" ? K::Union : op.text == "inter" ? K::Inter : K::Diff, op);
      e->kids.push_back(std::move(a));
      e->kids.push_back(setPrimary());
      a = std::move(e);
    }
    return a;
  }
  ExprP setPrimary() {
    Token at = cur();
    if (is("{")) {
      // {} , {i in S: ...} or a list
      if (peek().text == "}" && peek().kind == T::Punct) {
        next();
        next();
        return make(K::SetList, at);
      }
      bool build = peek().kind == T::Name && peek(2).text == "in" && peek(2).kind == T::Name;
      if (peek().text == "(" && peek().kind == T::Punct) {
        size_t k = at_ + 2;
        while (k < t_.size() && t_[k].text != ")" && t_[k].kind != T::End) ++k;
        build = k + 1 < t_.size() && t_[k + 1].text == "in" && t_[k + 1].kind == T::Name;
      }
      if (build) {
        auto e = make(K::SetBuild, at);
        e->idx = indexing();
        return e;
      }
      next();
      auto e = make(K::SetList, at);
      do {
        if (is("(")) {
          auto tup = make(K::Tuple, cur());
          next();
          do tup->kids.push_back(element());
          while (accept(","));
          expect(")");
          e->kids.push_back(std::move(tup));
        } else {
          e->kids.push_back(element());
        }
      } while (accept(","));
      expect("}");
      return e;
    }
    if (is("(")) {
      next();
      ExprP e = setExpr();
      expect(")");
      return e;
    }
    ExprP a = sumExpr();
    if (accept("..")) {
      auto e = make(K::Range, at);
      e->kids.push_back(std::move(a));
      e->kids.push_back(sumExpr());
      if (accept("by")) e->kids.push_back(sumExpr());
      return e;
    }
    if (a->kind != K::Ref) throw ParseError(at.line, at.column, "expected a set");
    return a;
  }
  // An element of a literal set: a bare name is a symbol.
  ExprP element() {
    Token at = cur();
    if (cur().kind == T::Name && peek().kind == T::Punct && (peek().text == "," || peek().text == "}" || peek().text == ")")) {
      auto e = make(K::Str, at);
      e->text = std::string(cur().text);
      next();
      return e;
    }
    return sumExpr();
  }

  // ---- conditions
  ExprP condition() {
    Depth guard(*this);
    ExprP a = conjunction();
    while (is("or")) {
      auto e = make(K::Or, cur());
      next();
      e->kids.push_back(std::move(a));
      e->kids.push_back(conjunction());
      a = std::move(e);
    }
    return a;
  }
  ExprP conjunction() {
    ExprP a = negation();
    while (is("and")) {
      auto e = make(K::And, cur());
      next();
      e->kids.push_back(std::move(a));
      e->kids.push_back(negation());
      a = std::move(e);
    }
    return a;
  }
  ExprP negation() {
    Depth guard(*this);
    if (is("not")) {
      auto e = make(K::Not, cur());
      next();
      e->kids.push_back(negation());
      return e;
    }
    if (is("(")) {  // parenthesised condition, or an expression that starts with one
      size_t save = at_;
      try {
        next();
        ExprP c = condition();
        expect(")");
        if (c->kind >= K::Lt && c->kind <= K::In && !compares()) return c;
      } catch (const ParseError&) {
        backtracked();
      }
      at_ = save;
    }
    ExprP a = is("(") ? tupleOrExpr() : sumExpr();
    Token op = cur();
    if (is("in") || (is("not") && peek().text == "in")) {
      bool neg = is("not");
      next();
      if (neg) next();
      auto e = make(K::In, op);
      e->kids.push_back(std::move(a));
      e->kids.push_back(setExpr());
      if (!neg) return e;
      auto n = make(K::Not, op);
      n->kids.push_back(std::move(e));
      return n;
    }
    static const std::pair<const char*, K> ops[] = {{"<", K::Lt}, {"<=", K::Le}, {"=", K::Eq}, {"==", K::Eq},
                                                    {"!=", K::Ne}, {"<>", K::Ne}, {">=", K::Ge}, {">", K::Gt}};
    for (auto& [s, k] : ops)
      if (is(s)) {
        next();
        auto e = make(k, op);
        e->kids.push_back(std::move(a));
        e->kids.push_back(sumExpr());
        return e;
      }
    fail("expected a comparison, found " + show());
  }
  bool compares() const {
    for (const char* s : {"<", "<=", "=", "==", "!=", "<>", ">=", ">", "+", "-", "*", "/", "in"})
      if (is(s)) return true;
    return false;
  }
  ExprP tupleOrExpr() {
    size_t save = at_;
    Token at = cur();
    try {
      next();
      auto e = make(K::Tuple, at);
      do e->kids.push_back(sumExpr());
      while (accept(","));
      expect(")");
      if (e->kids.size() > 1) return e;
    } catch (const ParseError&) {
      backtracked();
    }
    at_ = save;
    return sumExpr();
  }

  // ---- arithmetic
  ExprP expr() { return sumExpr(); }
  ExprP sumExpr() {
    Depth guard(*this);
    ExprP a = product();
    while (is("+") || is("-")) {
      Token op = cur();
      next();
      auto e = make(op.text == "+" ? K::Add : K::Sub, op);
      e->kids.push_back(std::move(a));
      e->kids.push_back(product());
      a = std::move(e);
    }
    return a;
  }
  ExprP product() {
    ExprP a = unary();
    while (is("*") || is("/") || is("mod")) {
      Token op = cur();
      next();
      auto e = make(op.text == "*" ? K::Mul : op.text == "/" ? K::Div : K::Call, op);
      if (e->kind == K::Call) e->text = "mod";
      e->kids.push_back(std::move(a));
      e->kids.push_back(unary());
      a = std::move(e);
    }
    return a;
  }
  ExprP unary() {
    Depth guard(*this);
    Token at = cur();
    if (accept("-")) {
      auto e = make(K::Neg, at);
      e->kids.push_back(unary());
      return e;
    }
    if (accept("+")) return unary();
    ExprP a = primary();
    if (is("^")) {
      auto e = make(K::Pow, cur());
      next();
      e->kids.push_back(std::move(a));
      e->kids.push_back(unary());
      return e;
    }
    return a;
  }
  ExprP primary() {
    Token at = cur();
    if (at.kind == T::Number) {
      auto e = make(K::Num, at);
      try {
        e->num = Rational::parse(at.text);
      } catch (const std::invalid_argument& x) {
        fail(x.what());
      }
      next();
      return e;
    }
    if (at.kind == T::String) {
      auto e = make(K::Str, at);
      e->text = std::string(at.text);
      next();
      return e;
    }
    if (accept("(")) {
      ExprP e = expr();
      expect(")");
      return e;
    }
    if (accept("if")) {
      auto e = make(K::If, at);
      e->kids.push_back(condition());
      if (!accept("then")) fail("expected 'then', found " + show());
      e->kids.push_back(sumExpr());
      if (accept("else")) {
        e->kids.push_back(sumExpr());
      } else {
        e->kids.push_back(make(K::Num, at));
      }
      return e;
    }
    if (accept("generated")) return make(K::Generated, at);
    if (at.kind == T::Name && peek().text == "{" &&
        (at.text == "sum" || at.text == "prod" || at.text == "min" || at.text == "max")) {
      next();
      auto e = make(at.text == "sum" ? K::Sum : at.text == "prod" ? K::Prod : at.text == "min" ? K::MinOver : K::MaxOver, at);
      e->idx = indexing();
      e->kids.push_back(product());
      return e;
    }
    if (at.kind == T::Name && peek().text == "(" && peek().kind == T::Punct) {
      auto e = make(K::Call, at);
      e->text = std::string(at.text);
      static constexpr std::string_view known[] = {"abs", "floor", "ceil", "round", "sqrt", "min", "max", "card"};
      bool ok = false;
      for (auto k : known) ok |= k == at.text;
      if (!ok) fail("unknown function '" + e->text + "'");
      next();
      next();
      do e->kids.push_back(e->text == "card" ? setExpr() : sumExpr());
      while (accept(","));
      expect(")");
      return e;
    }
    if (at.kind != T::Name) fail("expected an expression, found " + show());
    auto e = make(K::Ref, at);
    e->text = name("a name");
    if (accept("[")) {
      do e->kids.push_back(sumExpr());
      while (accept(","));
      expect("]");
    }
    return e;
  }

  const std::vector<Token>& t_;
  // Conditions and tuples are told apart by trial; the budget keeps hostile input linear.
  void backtracked() const {
    if (++backtracks_ > 2000) fail("condition is too deeply nested");
  }
  size_t at_ = 0;
  int depth_ = 0;
  mutable int backtracks_ = 0;
};

}  // namespace

std::vector<Decl> parse(const std::vector<Token>& tokens) { return Parser(tokens).program(); }

}  // namespace fg::aml

namespace fg {
Model readModel(std::string_view text) {
  auto tokens = aml::lex(text);
  return aml::evaluate(aml::parse(tokens));
}
}  // namespace fg
