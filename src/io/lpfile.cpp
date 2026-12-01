// CPLEX-style LP format.
#include <cctype>
#include <unordered_map>

#include "io/formats.hpp"

namespace fg {

namespace {

enum class Tok { End, Name, Number, Plus, Minus, Le, Ge, Eq, Colon, Star, Caret, LBracket, RBracket, Slash };

struct Token {
  Tok kind;
  std::string_view text;
  int line, column;
};

bool nameStart(char c) {
  return std::isalpha(static_cast<unsigned char>(c)) || std::string_view("!\"#$%&(),;?@_'`{}~").find(c) != std::string_view::npos;
}
bool nameChar(char c) { return nameStart(c) || std::isdigit(static_cast<unsigned char>(c)) || c == '.'; }

class LpReader {
 public:
  explicit LpReader(std::string_view t) : text_(t) { lex(); }

  Problem read() {
    if (isWord("maximize") || isWord("maximise") || isWord("maximum") || isWord("max")) p_.maximize = true;
    else if (!(isWord("minimize") || isWord("minimise") || isWord("minimum") || isWord("min")))
      fail("expected Minimize or Maximize, found " + show());
    next();
    objective();
    if (!subjectTo()) fail("expected Subject To, found " + show());
    while (!sectionStart()) constraint();
    while (cur().kind != Tok::End) {
      if (isWord("bounds") || isWord("bound")) {
        next();
        while (!sectionStart()) bound();
      } else if (isWord("generals") || isWord("general") || isWord("gen") || isWord("integers") || isWord("integer") ||
                 isWord("int")) {
        next();
        while (!sectionStart()) p_.cols[existing()].integer = true;
      } else if (isWord("binaries") || isWord("binary") || isWord("bin")) {
        next();
        while (!sectionStart()) {
          Column& c = p_.cols[existing()];
          c.integer = true;
          c.lo = Rational(0);
          c.hi = Rational(1);
        }
      } else if (isWord("end")) {
        next();
        if (cur().kind != Tok::End) fail("text after End");
        break;
      } else {
        fail("expected Bounds, General, Binary or End, found " + show());
      }
    }
    return std::move(p_);
  }

 private:
  void lex() {
    int line = 1;
    size_t i = 0, ls = 0;
    auto push = [&](Tok k, size_t len) {
      toks_.push_back({k, text_.substr(i, len), line, static_cast<int>(i - ls) + 1});
      i += len;
    };
    while (i < text_.size()) {
      char c = text_[i];
      char d = i + 1 < text_.size() ? text_[i + 1] : '\0';
      if (c == '\n') {
        ++line;
        ls = ++i;
      } else if (std::isspace(static_cast<unsigned char>(c))) {
        ++i;
      } else if (c == '\\') {
        while (i < text_.size() && text_[i] != '\n') ++i;
      } else if (std::isdigit(static_cast<unsigned char>(c)) || (c == '.' && std::isdigit(static_cast<unsigned char>(d)))) {
        size_t k = i;
        auto digits = [&] {
          while (k < text_.size() && std::isdigit(static_cast<unsigned char>(text_[k]))) ++k;
        };
        digits();
        if (k < text_.size() && text_[k] == '.') {
          ++k;
          digits();
        }
        if (k < text_.size() && (text_[k] == 'e' || text_[k] == 'E')) {
          size_t save = k++;
          if (k < text_.size() && (text_[k] == '+' || text_[k] == '-')) ++k;
          size_t before = k;
          digits();
          if (k == before) k = save;
        }
        push(Tok::Number, k - i);
      } else if (nameStart(c)) {
        size_t k = i;
        while (k < text_.size() && nameChar(text_[k])) ++k;
        push(Tok::Name, k - i);
      } else if (c == '<' || c == '>') {
        push(c == '<' ? Tok::Le : Tok::Ge, d == '=' ? 2 : 1);
      } else if (c == '=') {
        push(d == '<' ? Tok::Le : d == '>' ? Tok::Ge : Tok::Eq, d == '<' || d == '>' ? 2 : 1);
      } else {
        Tok k;
        switch (c) {
          case '+': k = Tok::Plus; break;
          case '-': k = Tok::Minus; break;
          case ':': k = Tok::Colon; break;
          case '*': k = Tok::Star; break;
          case '^': k = Tok::Caret; break;
          case '[': k = Tok::LBracket; break;
          case ']': k = Tok::RBracket; break;
          case '/': k = Tok::Slash; break;
          default: throw ParseError(line, static_cast<int>(i - ls) + 1, std::string("unexpected character '") + c + "'");
        }
        push(k, 1);
      }
    }
    toks_.push_back({Tok::End, "", line, static_cast<int>(i - ls) + 1});
  }

  const Token& cur() const { return toks_[at_]; }
  const Token& peek(size_t k = 1) const { return toks_[std::min(at_ + k, toks_.size() - 1)]; }
  void next() {
    if (at_ + 1 < toks_.size()) ++at_;
  }
  std::string show() const { return cur().kind == Tok::End ? "end of file" : "'" + std::string(cur().text) + "'"; }
  [[noreturn]] void fail(const std::string& m) const { throw ParseError(cur().line, cur().column, m); }

  static bool same(std::string_view a, const char* b) {
    size_t i = 0;
    for (; i < a.size() && b[i]; ++i)
      if (std::tolower(static_cast<unsigned char>(a[i])) != b[i]) return false;
    return i == a.size() && !b[i];
  }
  bool isWord(const char* w) const { return cur().kind == Tok::Name && same(cur().text, w) && peek().kind != Tok::Colon; }
  bool subjectTo() {
    if (isWord("st") || isWord("s.t.") || isWord("st.")) {
      next();
      return true;
    }
    if (isWord("subject") || isWord("such")) {
      next();
      if (cur().kind == Tok::Name) next();
      return true;
    }
    return false;
  }
  bool sectionStart() const {
    if (cur().kind == Tok::End) return true;
    for (const char* w : {"bounds", "bound", "generals", "general", "gen", "integers", "integer", "int", "binaries",
                          "binary", "bin", "end"})
      if (isWord(w)) return true;
    return false;
  }

  int column(std::string_view name) {
    auto [it, fresh] = colOf_.try_emplace(std::string(name), static_cast<int>(p_.cols.size()));
    if (fresh) p_.addCol(std::string(name), Rational(), Rational(0), std::nullopt, false);
    return it->second;
  }
  int existing() {
    if (cur().kind != Tok::Name) fail("expected a variable name, found " + show());
    auto it = colOf_.find(std::string(cur().text));
    if (it == colOf_.end()) fail("variable " + show() + " does not appear in the model");
    next();
    return it->second;
  }
  Rational number() {
    Rational v;
    try {
      v = Rational::parse(cur().text);
    } catch (const std::invalid_argument& e) {
      fail(e.what());
    }
    next();
    return v;
  }

  struct Linear {
    std::vector<Term> terms;
    Rational constant;
  };
  // A linear expression; stops at anything that cannot continue it.
  Linear expression(bool objectiveBrackets, bool rightSide = false) {
    Linear e;
    bool first = true;
    for (;;) {
      int sign = 1;
      bool hadSign = false;
      while (cur().kind == Tok::Plus || cur().kind == Tok::Minus) {
        if (cur().kind == Tok::Minus) sign = -sign;
        hadSign = true;
        next();
      }
      if (cur().kind == Tok::LBracket && objectiveBrackets) {
        quadratic(sign);
      } else if (cur().kind == Tok::Number && (first || hadSign)) {
        int line = cur().line;
        Rational v = number();
        if (sign < 0) v = -v;
        if (cur().kind == Tok::Star) next();
        // After a relation, a name on the next line starts an unnamed constraint.
        if (cur().kind == Tok::Name && !(rightSide && cur().line != line) && !(objectiveBrackets ? startsSubject() : sectionStart()) && peek().kind != Tok::Colon) {
          e.terms.push_back({column(cur().text), v});
          next();
        } else {
          e.constant += v;
        }
      } else if (cur().kind == Tok::Name && (first || hadSign) && !(objectiveBrackets && startsSubject()) && !sectionStart()) {
        e.terms.push_back({column(cur().text), Rational(sign)});
        next();
      } else if (hadSign) {
        fail("expected a term after the sign, found " + show());
      } else {
        return e;
      }
      first = false;
    }
  }
  bool startsSubject() const {
    return isWord("subject") || isWord("such") || isWord("st") || isWord("s.t.") || isWord("st.");
  }
  // [ a x^2 + b x * y ] / 2
  void quadratic(int outer) {
    next();
    std::vector<QuadTerm> terms;
    while (cur().kind != Tok::RBracket) {
      int sign = outer;
      while (cur().kind == Tok::Plus || cur().kind == Tok::Minus) {
        if (cur().kind == Tok::Minus) sign = -sign;
        next();
      }
      Rational v(1);
      if (cur().kind == Tok::Number) v = number();
      if (cur().kind == Tok::Star) next();
      if (cur().kind != Tok::Name) fail("expected a variable in the quadratic part, found " + show());
      int i = column(cur().text);
      next();
      int j = i;
      if (cur().kind == Tok::Caret) {
        next();
        if (cur().text != "2") fail("only squares are allowed, found " + show());
        next();
      } else if (cur().kind == Tok::Star) {
        next();
        if (cur().kind != Tok::Name) fail("expected a variable after '*', found " + show());
        j = column(cur().text);
        next();
      } else {
        fail("expected '^ 2' or '* variable', found " + show());
      }
      if (sign < 0) v = -v;
      terms.push_back({std::min(i, j), std::max(i, j), v});
    }
    next();
    if (cur().kind != Tok::Slash || peek().text != "2") fail("the quadratic part must end with '] / 2'");
    next();
    next();
    for (auto& t : terms) {
      t.v *= Rational::ratio(1, 2);
      p_.quad.push_back(std::move(t));
    }
  }

  void objective() {
    if (cur().kind == Tok::Name && peek().kind == Tok::Colon) {
      p_.objName = std::string(cur().text);
      next();
      next();
    }
    Linear e = expression(true);
    for (auto& t : e.terms) p_.cols[t.col].cost += t.v;
    p_.offset = e.constant;
  }

  Tok relation() {
    Tok k = cur().kind;
    if (k != Tok::Le && k != Tok::Ge && k != Tok::Eq) fail("expected <=, >= or =, found " + show());
    next();
    return k;
  }

  void constraint() {
    std::string name;
    if (cur().kind == Tok::Name && peek().kind == Tok::Colon) {
      name = std::string(cur().text);
      next();
      next();
    } else {
      name = "R" + std::to_string(p_.rows.size() + 1);
    }
    Token start = cur();
    Linear a = expression(false);
    Tok r1 = relation();
    Linear b = expression(false, true);
    Bound lo, hi;
    std::vector<Term> terms;
    if (cur().kind == Tok::Le || cur().kind == Tok::Ge) {  // low <= expr <= high
      Tok r2 = relation();
      if (r2 != r1) fail("a range needs two relations of the same direction");
      Linear c = expression(false, true);
      if (!a.terms.empty() || !c.terms.empty()) fail("the outer sides of a range must be numbers");
      terms = std::move(b.terms);
      lo = a.constant - b.constant;
      hi = c.constant - b.constant;
      if (r1 == Tok::Ge) std::swap(lo, hi);
    } else {
      terms = std::move(a.terms);
      for (auto& t : b.terms) terms.push_back({t.col, -t.v});
      Rational rhs = b.constant - a.constant;
      if (r1 != Tok::Le) lo = rhs;
      if (r1 != Tok::Ge) hi = rhs;
    }
    if (terms.empty()) throw ParseError(start.line, start.column, "constraint '" + name + "' has no variables");
    if (!rowNames_.try_emplace(name, 1).second)
      throw ParseError(start.line, start.column, "duplicate constraint '" + name + "'");
    p_.addRow(name, lo, hi, std::move(terms));
  }

  // Number or infinity.
  bool boundValue(Bound& v, bool& infinite, int& sgn) {
    size_t save = at_;
    sgn = 1;
    while (cur().kind == Tok::Plus || cur().kind == Tok::Minus) {
      if (cur().kind == Tok::Minus) sgn = -sgn;
      next();
    }
    infinite = false;
    if (cur().kind == Tok::Number) {
      v = number();
      if (sgn < 0) v = -*v;
      return true;
    }
    if (cur().kind == Tok::Name && (same(cur().text, "inf") || same(cur().text, "infinity"))) {
      infinite = true;
      next();
      return true;
    }
    at_ = save;
    return false;
  }

  void bound() {
    Bound v;
    bool inf = false;
    int sgn = 1;
    Token start = cur();
    auto apply = [&](int j, Tok rel, bool infinite, int s, const Bound& b) {
      Column& c = p_.cols[j];
      if (rel == Tok::Le) {
        if (infinite) c.hi.reset();
        else c.hi = b;
        if (infinite && s < 0) throw ParseError(start.line, start.column, "upper bound cannot be -infinity");
      } else if (rel == Tok::Ge) {
        if (infinite) c.lo.reset();
        else c.lo = b;
        if (infinite && s > 0) throw ParseError(start.line, start.column, "lower bound cannot be +infinity");
      } else {
        if (infinite) throw ParseError(start.line, start.column, "a variable cannot be fixed at infinity");
        c.lo = c.hi = b;
      }
    };
    if (boundValue(v, inf, sgn)) {
      Tok r = relation();
      int j = existing();
      apply(j, r == Tok::Le ? Tok::Ge : r == Tok::Ge ? Tok::Le : Tok::Eq, inf, sgn, v);
      if (cur().kind == Tok::Le || cur().kind == Tok::Ge) {
        Tok r2 = relation();
        if (r2 != r) fail("a double bound needs two relations of the same direction");
        if (!boundValue(v, inf, sgn)) fail("expected a number, found " + show());
        apply(j, r2, inf, sgn, v);
      }
      return;
    }
    int j = existing();
    if (cur().kind == Tok::Name && same(cur().text, "free")) {
      next();
      p_.cols[j].lo.reset();
      p_.cols[j].hi.reset();
      return;
    }
    Tok r = relation();
    if (!boundValue(v, inf, sgn)) fail("expected a number, found " + show());
    apply(j, r, inf, sgn, v);
  }

  std::string_view text_;
  std::vector<Token> toks_;
  size_t at_ = 0;
  Problem p_;
  std::unordered_map<std::string, int> colOf_, rowNames_;
};

std::string lpNumber(const Rational& r) { return r.isInteger() ? r.str() : number(r.toDouble()); }

void writeTerm(std::string& o, const Rational& v, const std::string& name, bool& first) {
  o += v.sign() < 0 ? (first ? "- " : " - ") : (first ? "" : " + ");
  Rational a = v.abs();
  if (!a.isOne()) o += lpNumber(a) + " ";
  o += name;
  first = false;
}

}  // namespace

Problem readLp(std::string_view text) { return LpReader(text).read(); }

std::string writeLp(const Problem& original) {
  Problem p = withSafeNames(original, true);
  std::string o = p.maximize ? "Maximize\n " : "Minimize\n ";
  o += p.objName + ": ";
  bool first = true;
  std::vector<char> used(p.cols.size(), 0);
  for (auto& r : p.rows)
    for (auto& t : r.terms) used[t.col] = 1;
  for (auto& t : p.quad) used[t.i] = used[t.j] = 1;
  for (size_t j = 0; j < p.cols.size(); ++j)  // every variable has to appear somewhere
    if (!p.cols[j].cost.isZero() || !used[j]) writeTerm(o, p.cols[j].cost, p.cols[j].name, first);
  if (!p.offset.isZero() || (first && p.quad.empty())) {
    o += p.offset.sign() < 0 ? " - " : first ? "" : " + ";
    o += lpNumber(p.offset.abs());
    first = false;
  }
  if (!p.quad.empty()) {
    o += first ? "[ " : " + [ ";
    bool qf = true;
    for (auto& q : p.quad)
      writeTerm(o, q.v * Rational(2), q.i == q.j ? p.cols[q.i].name + " ^ 2" : p.cols[q.i].name + " * " + p.cols[q.j].name, qf);
    o += " ] / 2";
  }
  o += "\nSubject To\n";
  for (auto& r : p.rows) {
    if (!r.lo && !r.hi) continue;
    bool range = r.lo && r.hi && *r.lo != *r.hi;
    o += " " + r.name + ": ";
    if (range) o += lpNumber(*r.lo) + " <= ";
    first = true;
    for (auto& t : r.terms) writeTerm(o, t.v, p.cols[t.col].name, first);
    if (first) o += "0 " + (p.cols.empty() ? std::string("x") : p.cols[0].name);
    o += range || !r.lo ? " <= " : r.hi ? " = " : " >= ";
    o += lpNumber(range || !r.lo ? *r.hi : *r.lo) + "\n";
  }
  o += "Bounds\n";
  std::string gen;
  for (auto& c : p.cols) {
    if (!c.lo && !c.hi) o += " " + c.name + " free\n";
    else if (c.lo && c.hi && *c.lo == *c.hi) o += " " + c.name + " = " + lpNumber(*c.lo) + "\n";
    else if (!c.lo) o += " -inf <= " + c.name + " <= " + lpNumber(*c.hi) + "\n";
    else if (c.hi) o += " " + lpNumber(*c.lo) + " <= " + c.name + " <= " + lpNumber(*c.hi) + "\n";
    else if (!c.lo->isZero()) o += " " + c.name + " >= " + lpNumber(*c.lo) + "\n";
    if (c.integer) gen += " " + c.name + "\n";
  }
  if (!gen.empty()) o += "General\n" + gen;
  return o + "End\n";
}

}  // namespace fg
