// facetgrind-check: verifies a VIPR-style certificate in exact arithmetic. It shares the number
// types and the model readers with the solver, and nothing else. With --model it also compares the
// constraints of the certificate with the model file.
#include <algorithm>
#include <cstddef>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#include "io/aml.hpp"
#include "num/rational.hpp"

using fg::Rational;

namespace {

struct Bad : std::runtime_error {
  using std::runtime_error::runtime_error;
};

using Terms = std::map<int, Rational>;

struct Constraint {
  std::string name;
  char sense = 'G';
  Rational rhs;
  Terms terms;
  std::set<int> assumptions;  // lines this one depends on
  bool assumption = false;
};

bool absurd(const Constraint& c) {
  if (!c.terms.empty()) return false;
  int s = c.rhs.sign();
  return c.sense == 'G' ? s > 0 : c.sense == 'L' ? s < 0 : s != 0;
}

// Does every point satisfying a also satisfy b, by comparing them term for term?
bool dominates(const Constraint& a, const Constraint& b) {
  if (absurd(a)) return true;
  if (a.terms != b.terms) return false;
  if (b.sense == 'E') return a.sense == 'E' && a.rhs == b.rhs;
  if (a.sense != 'E' && a.sense != b.sense) return false;
  return b.sense == 'G' ? a.rhs >= b.rhs : a.rhs <= b.rhs;
}

struct Certificate {
  std::vector<std::string> names;
  std::vector<char> integer;
  bool minimise = true;
  Terms objective;
  std::vector<Constraint> lines;
  size_t givens = 0;
  bool infeasible = false;
  bool hasLower = false, hasUpper = false;
  Rational lower, upper;
  std::vector<Terms> solutions;
};

class Reader {
 public:
  explicit Reader(const std::string& path) : in_(path) {
    if (!in_) throw Bad("cannot open " + path);
  }

  Certificate read() {
    Certificate c;
    expect("VER");
    word();
    expect("VAR");
    size_t n = count();
    for (size_t i = 0; i < n; ++i) c.names.push_back(word());
    c.integer.assign(n, 0);
    expect("INT");
    for (size_t k = count(); k > 0; --k) c.integer[index(n)] = 1;
    expect("OBJ");
    std::string s = word();
    if (s != "min" && s != "max") throw Bad("objective must be min or max");
    c.minimise = s == "min";
    c.objective = terms(n);
    expect("CON");
    size_t m = count();
    count();
    for (size_t i = 0; i < m; ++i) c.lines.push_back(constraint(n, c.objective));
    c.givens = m;
    expect("RTP");
    s = word();
    if (s == "infeas") {
      c.infeasible = true;
    } else if (s == "range") {
      std::string a = word(), b = word();
      if (a != "-inf") c.hasLower = true, c.lower = number(a);
      if (b != "inf") c.hasUpper = true, c.upper = number(b);
    } else {
      throw Bad("unknown relation to prove '" + s + "'");
    }
    expect("SOL");
    for (size_t k = count(); k > 0; --k) {
      word();
      c.solutions.push_back(terms(n));
    }
    expect("DER");
    size_t d = count();
    for (size_t i = 0; i < d; ++i) {
      Constraint k = constraint(n, c.objective);
      derive(c, k);
      c.lines.push_back(std::move(k));
    }
    std::string rest;
    if (in_ >> rest) throw Bad("text after the last derivation");
    return c;
  }

 private:
  std::string word() {
    std::string s;
    while (in_ >> s) {
      if (s[0] != '%') return s;
      std::getline(in_, s);
    }
    throw Bad("unexpected end of the certificate");
  }
  void expect(const char* w) {
    std::string s = word();
    if (s != w) throw Bad(std::string("expected ") + w + ", found " + s);
  }
  Rational number(const std::string& s) {
    try {
      return Rational::parse(s);
    } catch (const std::invalid_argument&) {
      throw Bad("'" + s + "' is not a number");
    }
  }
  size_t count() {
    Rational r = number(word());
    if (!r.isInteger() || r.sign() < 0 || r > Rational(100'000'000)) throw Bad("bad count");
    return static_cast<size_t>(r.num().toInt64());
  }
  int index(size_t n) {
    size_t k = count();
    if (k >= n) throw Bad("index out of range");
    return static_cast<int>(k);
  }
  Terms terms(size_t n) {
    Terms t;
    for (size_t k = count(); k > 0; --k) {
      int j = index(n);
      Rational v = number(word());
      if (!t.emplace(j, v).second) throw Bad("repeated variable in a constraint");
      if (v.isZero()) t.erase(j);
    }
    return t;
  }
  Constraint constraint(size_t n, const Terms& objective) {
    Constraint c;
    c.name = word();
    std::string s = word();
    if (s != "G" && s != "L" && s != "E") throw Bad("sense must be G, L or E");
    c.sense = s[0];
    c.rhs = number(word());
    std::string first = word();
    if (first == "OBJ") {
      c.terms = objective;
      return c;
    }
    Rational r = number(first);
    if (!r.isInteger() || r.sign() < 0 || r > Rational(static_cast<long long>(n))) throw Bad("bad count");
    for (long long k = r.num().toInt64(); k > 0; --k) {
      int j = index(n);
      Rational v = number(word());
      if (!v.isZero() && !c.terms.emplace(j, v).second) throw Bad("repeated variable in a constraint");
    }
    return c;
  }

  // A combination that implies a constraint of the claimed sense.
  Constraint combine(const Certificate& c, char sense, std::set<int>& asms) {
    Constraint out;
    out.sense = sense;
    for (size_t k = count(); k > 0; --k) {
      const Constraint& p = c.lines[static_cast<size_t>(index(c.lines.size()))];
      Rational m = number(word());
      if (m.isZero()) continue;
      if (p.sense != 'E') {
        if (sense == 'E') throw Bad("an equation needs equations as parents");
        if ((p.sense == sense) != (m.sign() > 0)) throw Bad("multiplier with the wrong sign");
      }
      for (auto& [j, v] : p.terms) {
        Rational& t = out.terms[j];
        t += m * v;
        if (t.isZero()) out.terms.erase(j);
      }
      out.rhs += m * p.rhs;
      asms.insert(p.assumptions.begin(), p.assumptions.end());
    }
    return out;
  }

  void derive(const Certificate& c, Constraint& k) {
    expect("{");
    std::string kind = word();
    if (kind == "asm") {
      k.assumption = true;
      k.assumptions.insert(static_cast<int>(c.lines.size()));
    } else if (kind == "lin") {
      if (!dominates(combine(c, k.sense, k.assumptions), k)) throw Bad(k.name + ": combination does not imply the constraint");
    } else if (kind == "rnd") {
      if (k.sense == 'E') throw Bad(k.name + ": rounding an equation");
      Constraint r = combine(c, k.sense, k.assumptions);
      for (auto& [j, v] : r.terms)
        if (!c.integer[static_cast<size_t>(j)] || !v.isInteger()) throw Bad(k.name + ": rounding needs integral coefficients");
      r.rhs = k.sense == 'G' ? r.rhs.ceil() : r.rhs.floor();
      if (!dominates(r, k)) throw Bad(k.name + ": rounded combination does not imply the constraint");
    } else if (kind == "uns") {
      size_t n = c.lines.size();
      int i1 = index(n), l1 = index(n), i2 = index(n), l2 = index(n);
      const Constraint &a = c.lines[static_cast<size_t>(l1)], &b = c.lines[static_cast<size_t>(l2)];
      if (!a.assumption || !b.assumption) throw Bad(k.name + ": unsplitting on something that is not an assumption");
      if (a.terms != b.terms) throw Bad(k.name + ": the assumptions have different left-hand sides");
      for (auto& [j, v] : a.terms)
        if (!c.integer[static_cast<size_t>(j)] || !v.isInteger()) throw Bad(k.name + ": the split is not integral");
      const Constraint &le = a.sense == 'L' ? a : b, &ge = a.sense == 'L' ? b : a;
      if (le.sense != 'L' || ge.sense != 'G' || !le.rhs.isInteger() || ge.rhs != le.rhs + Rational(1))
        throw Bad(k.name + ": the assumptions do not cover all integers");
      const Constraint &p = c.lines[static_cast<size_t>(i1)], &q = c.lines[static_cast<size_t>(i2)];
      if (!dominates(p, k) || !dominates(q, k)) throw Bad(k.name + ": a branch does not imply the constraint");
      for (int t : p.assumptions)
        if (t != l1) k.assumptions.insert(t);
      for (int t : q.assumptions)
        if (t != l2) k.assumptions.insert(t);
    } else {
      throw Bad("unknown reason '" + kind + "'");
    }
    expect("}");
    word();  // line after which this one may be forgotten
  }

  std::ifstream in_;
};

void checkSolutions(const Certificate& c, bool& haveBest, Rational& best) {
  haveBest = false;
  for (auto& s : c.solutions) {
    for (auto& [j, v] : s)
      if (c.integer[static_cast<size_t>(j)] && !v.isInteger()) throw Bad("a solution is not integral");
    for (size_t i = 0; i < c.givens; ++i) {
      auto& k = c.lines[i];
      Rational a;
      for (auto& [j, v] : k.terms) {
        auto it = s.find(j);
        if (it != s.end()) a += v * it->second;
      }
      bool ok = k.sense == 'G' ? a >= k.rhs : k.sense == 'L' ? a <= k.rhs : a == k.rhs;
      if (!ok) throw Bad("a solution violates " + k.name);
    }
    Rational o;
    for (auto& [j, v] : c.objective) {
      auto it = s.find(j);
      if (it != s.end()) o += v * it->second;
    }
    if (!haveBest || (c.minimise ? o < best : o > best)) best = o;
    haveBest = true;
  }
}

void checkClaim(const Certificate& c) {
  bool have = false;
  Rational best;
  checkSolutions(c, have, best);
  auto proved = [&](const Constraint& goal) {
    for (auto& k : c.lines)
      if (k.assumptions.empty() && dominates(k, goal)) return true;
    return false;
  };
  if (c.infeasible) {
    if (have) throw Bad("claims infeasibility but lists a solution");
    Constraint goal;
    goal.rhs = Rational(1);
    if (!proved(goal)) throw Bad("no unconditional contradiction was derived");
    return;
  }
  Constraint goal;
  goal.terms = c.objective;
  if (c.minimise ? c.hasLower : c.hasUpper) {
    goal.sense = c.minimise ? 'G' : 'L';
    goal.rhs = c.minimise ? c.lower : c.upper;
    if (!proved(goal)) throw Bad("the bound on the objective was not derived");
  }
  if (c.minimise ? c.hasUpper : c.hasLower) {
    if (!have) throw Bad("no solution reaches the claimed value");
    if (c.minimise ? best > c.upper : best < c.lower) throw Bad("the solutions do not reach the claimed value");
  }
}

// Value of the smallest cut of a tour's graph (Stoer and Wagner); its nodes are merged one by one.
Rational smallestCut(const fg::LazyTour& t, const std::vector<Rational>& x) {
  size_t n = t.nodes.size();
  std::vector<std::vector<Rational>> w(n, std::vector<Rational>(n));
  for (auto& e : t.edges) {
    auto u = static_cast<size_t>(e.u), v = static_cast<size_t>(e.v);
    if (u == v) continue;
    w[u][v] += x[static_cast<size_t>(e.col)];
    w[v][u] += x[static_cast<size_t>(e.col)];
  }
  std::vector<size_t> left;
  for (size_t i = 0; i < n; ++i) left.push_back(i);
  bool have = false;
  Rational best;
  while (left.size() > 1) {
    std::vector<size_t> rest(left.begin() + 1, left.end());
    size_t prev = left[0], last = left[0];
    std::vector<Rational> near(n);
    while (!rest.empty()) {
      prev = last;
      size_t k = 0;
      for (size_t i = 0; i < rest.size(); ++i) near[rest[i]] += w[last][rest[i]];
      for (size_t i = 1; i < rest.size(); ++i)
        if (near[rest[i]] > near[rest[k]]) k = i;
      last = rest[k];
      rest.erase(rest.begin() + static_cast<std::ptrdiff_t>(k));
    }
    if (!have || near[last] < best) best = near[last];
    have = true;
    for (size_t i : left) {
      if (i == prev || i == last) continue;
      w[prev][i] += w[last][i];
      w[i][prev] += w[i][last];
    }
    left.erase(std::find(left.begin(), left.end(), last));
  }
  return have ? best : Rational(2);
}

// Every constraint of the certificate must come from the model; lazy rows must be cut sets of a
// declared tour. The certificate may leave constraints out, which only weakens its bounds, so the
// solutions are checked against the whole model.
void compareModel(const Certificate& c, const std::string& path) {
  std::string text = fg::readFile(path);
  fg::Model m;
  auto ends = [&](const char* s) { return path.size() > std::strlen(s) && path.compare(path.size() - std::strlen(s), std::string::npos, s) == 0; };
  if (ends(".mps")) m.problem = fg::readMps(text, fg::MpsFlavour::Free);
  else if (ends(".lp")) m.problem = fg::readLp(text);
  else if (ends(".fgm")) m = fg::readModel(text);
  else throw Bad("the model must be a .mps, .lp or .fgm file");
  const fg::Problem& p = m.problem;
  if (!p.quad.empty()) throw Bad("certificates are for linear objectives");
  if (p.cols.size() != c.names.size()) throw Bad("the model has a different number of variables");
  std::multimap<std::string, int> want;
  auto key = [](char s, const Rational& rhs, const Terms& t) {
    std::string k = std::string(1, s) + rhs.str();
    for (auto& [j, v] : t) k += " " + std::to_string(j) + ":" + v.str();
    return k;
  };
  auto add = [&](const fg::Bound& lo, const fg::Bound& hi, const Terms& t) {
    if (lo && hi && *lo == *hi && t.size() != 1) {
      want.emplace(key('E', *lo, t), 0);
      return;
    }
    if (lo) want.emplace(key('G', *lo, t), 0);
    if (hi) want.emplace(key('L', *hi, t), 0);
    if (lo && hi && *lo == *hi) want.emplace(key('E', *lo, t), 0);
  };
  Terms obj;
  for (size_t j = 0; j < p.cols.size(); ++j) {
    auto& col = p.cols[j];
    if (col.name != c.names[j] || col.integer != (c.integer[j] != 0)) throw Bad("variable " + col.name + " differs from the model");
    Rational v = p.maximize ? -col.cost : col.cost;
    if (!v.isZero()) obj[static_cast<int>(j)] = v;
    add(col.lo, col.hi, {{static_cast<int>(j), Rational(1)}});
  }
  if (obj != c.objective || !c.minimise) throw Bad("the objective differs from the model");
  for (auto& r : p.rows) {
    Terms t;
    for (auto& e : r.terms) t[e.col] = e.v;
    add(r.lo, r.hi, t);
  }
  for (size_t i = 0; i < c.givens; ++i) {
    auto& k = c.lines[i];
    if (want.count(key(k.sense, k.rhs, k.terms))) continue;
    bool cut = false;
    for (auto& t : m.tours) {
      // Edges in the row must join different sides, all others the same side.
      std::vector<int> side(t.nodes.size(), -1);
      std::set<int> in;
      bool unit = k.sense == 'G' && k.rhs == Rational(2);
      for (auto& [j, v] : k.terms) {
        unit = unit && v.isOne();
        in.insert(j);
      }
      if (!unit || in.empty()) continue;
      size_t known = 0;
      for (auto& e : t.edges) known += in.count(e.col);
      if (known != in.size()) continue;
      bool ok = true;
      side[0] = 0;
      for (bool more = true; more && ok;) {
        more = false;
        for (auto& e : t.edges) {
          int flip = in.count(e.col) ? 1 : 0;
          if (side[e.u] >= 0 && side[e.v] < 0) side[e.v] = side[e.u] ^ flip, more = true;
          else if (side[e.v] >= 0 && side[e.u] < 0) side[e.u] = side[e.v] ^ flip, more = true;
          else if (side[e.u] >= 0 && side[e.v] >= 0 && (side[e.u] ^ side[e.v]) != flip) ok = false;
        }
      }
      cut = cut || ok;
    }
    if (!cut) throw Bad("constraint " + k.name + " is not in the model");
  }
  for (auto& s : c.solutions) {
    std::vector<Rational> x(p.cols.size());
    for (auto& [j, v] : s) x[static_cast<size_t>(j)] = v;
    std::string why = p.violation(x);
    if (!why.empty()) throw Bad("a solution violates the model: " + why);
    for (auto& t : m.tours)
      if (smallestCut(t, x) < Rational(2)) throw Bad("a solution is not a tour");
  }
}

}  // namespace

int main(int argc, char** argv) {
  std::string cert, model;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--model") == 0 && i + 1 < argc) model = argv[++i];
    else if (argv[i][0] == '-' || !cert.empty()) cert = "", i = argc;
    else cert = argv[i];
  }
  if (cert.empty()) {
    std::cerr << "usage: facetgrind-check CERTIFICATE [--model FILE]\n";
    return 2;
  }
  try {
    Certificate c = Reader(cert).read();
    checkClaim(c);
    if (!model.empty()) compareModel(c, model);
    size_t der = c.lines.size() - c.givens;
    if (c.infeasible) std::cout << "verified infeasible";
    else if (c.hasLower && c.hasUpper && c.lower == c.upper) std::cout << "verified optimal " << c.lower.str();
    else std::cout << "verified range " << (c.hasLower ? c.lower.str() : "-inf") << " " << (c.hasUpper ? c.upper.str() : "inf");
    std::cout << "  (" << c.givens << " constraints, " << der << " derivations" << (model.empty() ? "" : ", matches the model") << ")\n";
    return 0;
  } catch (const fg::ParseError& e) {
    std::cout << "rejected: " << model << ":" << e.what() << "\n";
  } catch (const std::exception& e) {
    std::cout << "rejected: " << e.what() << "\n";
  }
  return 1;
}
