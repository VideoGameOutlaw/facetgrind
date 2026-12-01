// Readers and writers: round trips, exact error positions, and mutation fuzzing.
#include <functional>
#include <random>

#include "check.hpp"
#include "io/aml.hpp"
#include "lp/lp_solve.hpp"

using namespace fg;

static std::string errorOf(const std::function<void()>& f) {
  try {
    f();
  } catch (const ParseError& e) {
    return e.what();
  }
  return "no error";
}
#define CHECK_ERROR(call, text)                                                        \
  do {                                                                                 \
    std::string got = errorOf([&] { (void)(call); });                                  \
    if (!CHECK(got == (text))) std::printf("  got:  %s\n  want: %s\n", got.c_str(), text); \
  } while (0)

static bool same(const Problem& a, const Problem& b) {
  if (a.maximize != b.maximize || a.offset != b.offset || a.cols.size() != b.cols.size() || a.rows.size() != b.rows.size()) return false;
  for (size_t j = 0; j < a.cols.size(); ++j) {
    auto &c = a.cols[j], &d = b.cols[j];
    if (c.name != d.name || c.cost != d.cost || c.lo != d.lo || c.hi != d.hi || c.integer != d.integer) return false;
  }
  for (size_t i = 0; i < a.rows.size(); ++i) {
    auto &r = a.rows[i], &s = b.rows[i];
    if (r.name != s.name || r.lo != s.lo || r.hi != s.hi || r.terms.size() != s.terms.size()) return false;
    for (size_t k = 0; k < r.terms.size(); ++k)
      if (r.terms[k].col != s.terms[k].col || r.terms[k].v != s.terms[k].v) return false;
  }
  if (a.quad.size() != b.quad.size()) return false;
  for (size_t k = 0; k < a.quad.size(); ++k)
    if (a.quad[k].i != b.quad[k].i || a.quad[k].j != b.quad[k].j || a.quad[k].v != b.quad[k].v) return false;
  return true;
}

static const char* kMps = R"(* comment
NAME          TEST
ROWS
 N  COST
 L  LIM1
 G  LIM2
 E  MYEQN
COLUMNS
    MARKER    'MARKER'                 'INTORG'
    X         COST      1.0            LIM1      1.0
    X         LIM2      1.0
    MARKER    'MARKER'                 'INTEND'
    Y         COST      2.5            LIM1      1.0
    Y         MYEQN     -1.0
    Z         COST      -1.0           MYEQN     1.0
RHS
    RHS       LIM1      4.0            LIM2      1.0
    RHS       MYEQN     7.0            COST      -10.0
RANGES
    RNG       LIM1      2.5            MYEQN     -3.0
BOUNDS
 UP BND       X         4.0
 LO BND       Y         -1.0
 UP BND       Y         1.0
 FR BND       Z
ENDATA
)";

static const char* kLp = R"(\ comment
Maximize
 obj: 3 x + 2.5 y - z + [ 2 x ^ 2 + 4 x * y ] / 2 + 10
Subject To
 c1: x + y <= 4
 c2: -2 <= x - z <= 8
 c3: 2 x + 3 y - 0.5 z >= -1e1
 eq: y + z = 2
Bounds
 x <= 40
 -5 <= y <= 5
 z free
General
 x
End
)";

static const char* kModel = R"(
set I := 1..3;
set P := {(i, j) in {a in I, b in I: a < b}};
)";

int main() {
  Problem m = readMps(kMps, MpsFlavour::Free);
  CHECK(m.cols.size() == 3 && m.rows.size() == 3 && m.offset == Rational(10));
  CHECK(m.cols[0].integer && !m.cols[1].integer && *m.cols[0].hi == Rational(4));
  CHECK(*m.rows[0].lo == Rational::parse("1.5") && *m.rows[0].hi == Rational(4));
  CHECK(*m.rows[2].lo == Rational(4) && *m.rows[2].hi == Rational(7));
  CHECK(!m.cols[2].lo && !m.cols[2].hi && m.cols[2].cost == Rational(-1));
  CHECK(same(m, readMps(writeMps(m), MpsFlavour::Free)));
  CHECK(same(m, readMps(kMps, MpsFlavour::Fixed)));
  Problem l = readLp(kLp);
  CHECK(l.maximize && l.offset == Rational(10) && l.quad.size() == 2 && l.quad[1].v == Rational(2));
  CHECK(*l.rows[1].lo == Rational(-2) && *l.rows[2].lo == Rational(-10) && *l.rows[3].lo == *l.rows[3].hi);
  CHECK(same(l, readLp(writeLp(l))));
  CHECK(same(l, readMps(writeMps(l), MpsFlavour::Free)));
  // Unnamed constraints on consecutive lines.
  Problem un = readLp("min\n x + y\nst\n x + 2 y >= 3\n 3 x + y >= 4\nend\n");
  CHECK(un.rows.size() == 2 && *un.rows[0].lo == Rational(3) && un.rows[1].terms.size() == 2);
  // Decimals are exact.
  CHECK(readLp("min\n 0.1 x\nst\n c: x >= 1\nend").cols[0].cost == Rational::ratio(1, 10));

  CHECK_ERROR(readMps("NAME X\nROWS\n N C\nCOLUMNS\n X R 1\nENDATA\n", MpsFlavour::Free), "5:4: unknown row 'R'");
  CHECK_ERROR(readMps("NAME X\nROWS\n N C\n Q R\nENDATA\n", MpsFlavour::Free), "4:2: row type must be N, E, L or G, found 'Q'");
  CHECK_ERROR(readMps("NAME X\nROWS\n N C\n L R\n L R\nENDATA\n", MpsFlavour::Free), "5:4: duplicate row 'R'");
  CHECK_ERROR(readMps("NAME X\nROWS\n N C\nCOLUMNS\n X C abc\nENDATA\n", MpsFlavour::Free), "5:6: 'abc' is not a number");
  CHECK_ERROR(readMps("NAME X\nROWS\n N C\n", MpsFlavour::Free), "3:1: missing ENDATA");
  CHECK_ERROR(readMps("NAME X\nROWS\n N C\nCOLUMNS\n X C 1\nBOUNDS\n UP B Z 3\nENDATA\n", MpsFlavour::Free), "7:7: unknown column 'Z'");
  CHECK_ERROR(readLp("Minimize\n x +\nSubject To\n c: x >= 1\nEnd\n"), "3:1: expected a term after the sign, found 'Subject'");
  CHECK_ERROR(readLp("Minimize\n x\nSubject To\n c: x + >= 1\nEnd\n"), "4:9: expected a term after the sign, found '>='");
  CHECK_ERROR(readLp("Minimize\n x\nSubject To\n c: x >= 1\n c: x <= 2\nEnd\n"), "5:5: duplicate constraint 'c'");
  CHECK_ERROR(readLp("Minimize\n x\nSubject To\n c: x >= 1\nBounds\n y <= 2\nEnd\n"), "6:2: variable 'y' does not appear in the model");
  CHECK_ERROR(readLp("Solve\n x\n"), "1:1: expected Minimize or Maximize, found 'Solve'");
  CHECK_ERROR(readLp("min\n x $% y\n"), "2:4: expected Subject To, found '$%'");

  // ---- modelling language
  std::string base = kModel;
  auto model = [&](const std::string& rest) { return readModel(base + rest).problem; };
  Problem a = model("param c {I} := 1 2.5, 2 -1, 3 4;\nvar x {i in I} >= 0 <= i integer;\nvar y {P};\n"
                    "maximize z: sum{i in I} c[i] * x[i] - sum{(i, j) in P} y[i, j];\n"
                    "subject to r {i in I: i != 2}: 1 <= x[i] + sum{(k, j) in P: k = i} y[k, j] <= 5;\n");
  CHECK(a.cols.size() == 6 && a.rows.size() == 2 && a.maximize);
  CHECK(a.cols[3].name == "y[1,2]" && a.rows[0].name == "r[1]" && a.rows[0].terms.size() == 3 && *a.cols[2].hi == Rational(3));
  Problem b = model("param t {I, I} default 0 : 1 2 3 := 1 1 2 3 2 4 5 6;\nvar x free;\nminimize o: t[2, 3] * x + t[3, 1];\n"
                    "subject to c: x >= if card(P) = 3 and not (1 > 2) then 2^3 - 7 / 2 else 0;\n");
  CHECK(b.cols[0].cost == Rational(6) && *b.rows[0].lo == Rational::parse("4.5") && b.offset.isZero() && !b.cols[0].lo);
  Problem f = model("param p {i in I} := round(sqrt(i * 1000)) + i mod 2 + max(i, 2) + min{j in I: j > i or j = 3} j + prod{j in 1..i} j;\n"
                    "var x {I};\nminimize o: sum{i in I} p[i] * x[i];\n");
  CHECK(f.cols[0].cost == Rational(32 + 1 + 2 + 2 + 1) && f.cols[2].cost == Rational(55 + 1 + 3 + 3 + 6));
  Problem s = model("set A := {p, q, \"two words\"} union {r} diff {q};\nvar v {A};\nminimize o: v[\"two words\"] + v[\"r\"];\n");
  CHECK(s.cols.size() == 3 && s.cols[2].cost == Rational(1) && s.cols[0].cost.isZero());
  Problem q = model("var x;\nvar y;\nminimize o: (x - 2 * y)^2 + 3 * x * y - 4 * (x + 1);\n");
  CHECK(q.quad.size() == 3 && q.quad[1].v == Rational(-1) && q.offset == Rational(-4));

  CHECK_ERROR(readModel("var x;\nminimize o: x + zz;\n"), "2:17: unknown name 'zz'");
  CHECK_ERROR(readModel("param width := 3;\nvar x;\nminimize o: widht * x;\n"), "3:13: unknown name 'widht', did you mean 'width'?");
  CHECK_ERROR(readModel("set I := 1..3;\nvar x {I};\nminimize o: x[4];\n"), "3:13: there is no variable x[4]");
  CHECK_ERROR(readModel("set I := 1..3;\nvar x {I};\nminimize o: x;\n"), "3:13: 'x' needs 1 subscripts, found 0");
  CHECK_ERROR(readModel("var x;\nsubject to c: x * x <= 1;\n"), "2:1: constraint c is not linear");
  CHECK_ERROR(readModel("var x;\nminimize o: x / 0;\n"), "2:15: division by zero");
  CHECK_ERROR(readModel("var x;\nminimize o: x\n"), "3:1: expected ';', found end of file");
  CHECK_ERROR(readModel("var x;\nvar x;\n"), "2:1: 'x' is already declared");
  CHECK_ERROR(readModel("set I := 1..2;\nparam p {I} := 1 5, 3 6;\n"), "2:21: p[3] is outside the index set");
  CHECK_ERROR(readModel("set I := 1..2;\nparam p {I} := 1 5;\nvar x;\nminimize o: p[2] * x;\n"), "4:13: 'p[2]' has no value");
  CHECK_ERROR(readModel("param p := 1 + ;\n"), "1:16: expected an expression, found ';'");
  CHECK_ERROR(readModel("var x <= ?;\n"), "1:10: unexpected character '?'");
  CHECK_ERROR(readModel("param s := \"abc;\n"), "1:12: string is not closed");
  CHECK_ERROR(readModel("var x;\nsubject to c: 1 <= 0;\n"), "2:1: constraint c has no variables and is false");
  CHECK_ERROR(readModel("set I := 1..100000;\nset J := {i in I, j in I: i + j = 0};\n"), "2:19: the model is too large to expand");
  CHECK_ERROR(readModel("var x;\nminimize o: x ^ 3;\n"), "2:15: a variable can only be squared");

  Problem basisP = readLp(kLp);
  CHECK_ERROR(readBasis("NAME\n XU nope c1\nENDATA\n", basisP), "2:1: unknown column 'nope'");

  // ---- fuzzing: mutated inputs must parse or raise ParseError, nothing else, and terminate.
  std::mt19937 rng(99);
  std::vector<std::string> seeds = {
      kMps, kLp,
      base + "param c {I} := 1 2.5, 2 -1, 3 4;\nvar x {i in I} >= 0 <= i integer;\nvar y {P} binary;\nmaximize z: sum{i in I} c[i] * x[i];\n"
             "subject to r {i in I: not (i != 2 or (1, 2) in P)}: 1 <= x[i] + sum{(k, j) in P: k = i} y[k, j] <= if i > 1 then 5 else 2^2;\n"
             "lazy tour y over I;\n",
      "set W := {a, b};\nparam d {W} := a 3, b 4;\nminimize o: 0;\nsubject to m {w in W}: generated >= d[w];\n"
      "generate p integer cost 1 { var c {W} integer <= 3; subject to f: sum{w in W} c[w] <= 4; enters m {w in W}: c[w]; }\n"};
  long parsed = 0, rejected = 0;
  static const char* bits[] = {"(", ")", "{", "}", "[", "]", "..", ":=", "<=", "sum", "in", "if", "-", "1e9", "99999999999999999999", "/", "^", ";", "\n", "0", "x", "'MARKER'", "RHS\n", "BOUNDS\n", "inf", "\x80", "\"", "not", "1e-4000"};
  for (long k = 0; k < testing::scaled(20000); ++k) {
    size_t which = rng() % seeds.size();
    std::string t = seeds[which];
    int edits = 1 + static_cast<int>(rng() % 6);
    for (int e = 0; e < edits; ++e) {
      size_t at = t.empty() ? 0 : rng() % t.size();
      switch (rng() % 5) {
        case 0: if (!t.empty()) t.erase(at, 1 + rng() % 8); break;
        case 1: t.insert(at, bits[rng() % (sizeof bits / sizeof *bits)]); break;
        case 2: if (!t.empty()) t[at] = static_cast<char>(32 + rng() % 95); break;
        case 3: {
          size_t from = t.empty() ? 0 : rng() % t.size();
          t.insert(at, t.substr(from, rng() % 30));
          break;
        }
        default: t.resize(at); break;
      }
    }
    try {
      if (which == 0) readMps(t, k % 2 ? MpsFlavour::Free : MpsFlavour::Fixed);
      else if (which == 1) readLp(t);
      else readModel(t);
      ++parsed;
    } catch (const ParseError& e) {
      if (!CHECK(e.line >= 1 && e.column >= 1)) std::printf("  %s\n", e.what());
      ++rejected;
    }
  }
  std::string deep(5000, '(');
  CHECK_THROWS(readModel("var x;\nminimize o: " + deep));
  std::string ifs;
  for (int i = 0; i < 100; ++i) ifs += "if (";
  CHECK_THROWS(readModel("var x;\nminimize o: " + ifs));
  std::printf("fuzzing: %ld parsed, %ld rejected\n", parsed, rejected);
  CHECK(parsed > 0 && rejected > 0);
  return testing::report("io");
}
