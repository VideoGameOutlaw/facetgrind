#include "mip/proof.hpp"

#include <map>
#include <stdexcept>

namespace fg {

ProofLog::ProofLog(const Problem& p) : p_(p) {
  for (size_t j = 0; j < p.cols.size(); ++j) {
    auto& c = p.cols[j];
    int col = static_cast<int>(j);
    loVal_.push_back(c.lo);
    hiVal_.push_back(c.hi);
    lo_.push_back(c.lo ? given("lb_" + c.name, {{col, Rational(1)}}, Sense::Ge, *c.lo) : -1);
    hi_.push_back(c.hi ? given("ub_" + c.name, {{col, Rational(1)}}, Sense::Le, *c.hi) : -1);
  }
  // Integer variables with fractional bounds: round them at once.
  for (size_t j = 0; j < p.cols.size(); ++j) {
    int col = static_cast<int>(j);
    if (!p.cols[j].integer) continue;
    if (loVal_[j] && !loVal_[j]->isInteger()) tightenLo(col, rnd({{lo_[j], Rational(1)}}, Sense::Ge));
    if (hiVal_[j] && !hiVal_[j]->isInteger()) tightenHi(col, rnd({{hi_[j], Rational(1)}}, Sense::Le));
  }
}

int ProofLog::given(std::string name, std::vector<Term> terms, Sense s, Rational rhs) {
  Derived d;
  d.kind = Derived::Given;
  d.name = std::move(name);
  d.terms = std::move(terms);
  d.sense = s;
  d.rhs = std::move(rhs);
  items_.push_back(std::move(d));
  return size() - 1;
}

int ProofLog::addRow(const Row& r, int& idLo, int& idHi) {
  idLo = idHi = -1;
  if (r.lo && r.hi && *r.lo == *r.hi) return idLo = idHi = given(r.name, r.terms, Sense::Eq, *r.lo);
  if (r.lo) idLo = given(r.name + (r.hi ? "_lo" : ""), r.terms, Sense::Ge, *r.lo);
  if (r.hi) idHi = given(r.name + (r.lo ? "_hi" : ""), r.terms, Sense::Le, *r.hi);
  return idLo >= 0 ? idLo : idHi;
}

bool ProofLog::combine(const Multipliers& m, Sense s, Derived& out) const {
  std::map<int, Rational> sum;
  out.rhs = Rational();
  out.sense = s;
  for (auto& [id, mult] : m) {
    if (mult.isZero()) continue;
    const Derived& d = items_[id];
    if (d.sense != Sense::Eq) {
      bool same = d.sense == s;
      if (same != (mult.sign() > 0)) return false;
    }
    for (auto& t : d.terms) sum[t.col] += mult * t.v;
    out.rhs += mult * d.rhs;
    out.parents.push_back({id, mult});
  }
  for (auto& [j, v] : sum)
    if (!v.isZero()) out.terms.push_back({j, v});
  return true;
}

int ProofLog::lin(const Multipliers& m, Sense s) {
  Derived d;
  d.kind = Derived::Lin;
  if (!combine(m, s, d)) throw std::logic_error("proof: multiplier has the wrong sign");
  items_.push_back(std::move(d));
  return size() - 1;
}

int ProofLog::rnd(const Multipliers& m, Sense s) {
  Derived d;
  d.kind = Derived::Rnd;
  if (!combine(m, s, d)) throw std::logic_error("proof: multiplier has the wrong sign");
  for (auto& t : d.terms)
    if (!t.v.isInteger() || !p_.cols[t.col].integer) return -1;
  d.rhs = s == Sense::Ge ? d.rhs.ceil() : d.rhs.floor();
  items_.push_back(std::move(d));
  return size() - 1;
}

int ProofLog::weaken(int id, const Rational& rhs) {
  Derived d;
  d.kind = Derived::Lin;
  d.terms = items_[id].terms;
  d.sense = items_[id].sense == Sense::Eq ? Sense::Ge : items_[id].sense;
  d.rhs = rhs;
  bool ok = d.sense == Sense::Ge ? rhs <= items_[id].rhs : rhs >= items_[id].rhs;
  if (!ok) throw std::logic_error("proof: weakening is not weaker");
  d.parents.push_back({id, Rational(1)});
  items_.push_back(std::move(d));
  return size() - 1;
}

std::pair<int, int> ProofLog::split(const std::vector<Term>& terms, const Rational& k) {
  Derived d;
  d.kind = Derived::Asm;
  d.terms = terms;
  d.sense = Sense::Le;
  d.rhs = k;
  items_.push_back(d);
  d.sense = Sense::Ge;
  d.rhs = k + Rational(1);
  items_.push_back(std::move(d));
  return {size() - 2, size() - 1};
}

int ProofLog::unsplit(int a, int la, int b, int lb, const std::vector<Term>& terms, Sense s, const Rational& rhs) {
  Derived d;
  d.kind = Derived::Uns;
  d.terms = terms;
  d.sense = s;
  d.rhs = rhs;
  d.a = a;
  d.la = la;
  d.b = b;
  d.lb = lb;
  items_.push_back(std::move(d));
  return size() - 1;
}

bool ProofLog::isAbsurd(int id) const {
  const Derived& d = items_[id];
  if (!d.terms.empty()) return false;
  int s = d.rhs.sign();
  return d.sense == Sense::Ge ? s > 0 : d.sense == Sense::Le ? s < 0 : s != 0;
}

void ProofLog::tightenLo(int j, int id) {
  lo_[j] = id;
  loVal_[j] = items_[id].rhs;
}
void ProofLog::tightenHi(int j, int id) {
  hi_[j] = id;
  hiVal_[j] = items_[id].rhs;
}

namespace {
void writeTerms(std::string& o, const std::vector<Term>& t) {
  o += std::to_string(t.size());
  for (auto& e : t) o += " " + std::to_string(e.col) + " " + e.v.str();
}
}  // namespace

std::string ProofLog::write(int finalId, const std::vector<Rational>* sol, const Rational* obj, size_t* lines) const {
  std::vector<char> need(items_.size(), 0);
  need[finalId] = 1;
  for (int i = finalId; i >= 0; --i) {
    if (!need[i]) continue;
    auto& d = items_[i];
    for (auto& [q, v] : d.parents) need[q] = 1;
    if (d.kind == Derived::Uns) need[d.a] = need[d.la] = need[d.b] = need[d.lb] = 1;
  }
  std::vector<int> number(items_.size(), -1);
  int next = 0;
  for (size_t i = 0; i < items_.size(); ++i)
    if (items_[i].kind == Derived::Given) number[i] = next++;
  int givens = next;
  for (size_t i = 0; i < items_.size(); ++i)
    if (items_[i].kind != Derived::Given && need[i]) number[i] = next++;
  std::string o = "VER 1.0\nVAR " + std::to_string(p_.cols.size()) + "\n";
  for (auto& c : p_.cols) o += c.name + "\n";
  std::string ints;
  int ni = 0;
  for (size_t j = 0; j < p_.cols.size(); ++j)
    if (p_.cols[j].integer) {
      ints += std::to_string(j) + "\n";
      ++ni;
    }
  o += "INT " + std::to_string(ni) + "\n" + ints + "OBJ min\n";
  std::vector<Term> c;
  for (size_t j = 0; j < p_.cols.size(); ++j)
    if (!p_.cols[j].cost.isZero()) c.push_back({static_cast<int>(j), p_.maximize ? -p_.cols[j].cost : p_.cols[j].cost});
  writeTerms(o, c);
  o += "\nCON " + std::to_string(givens) + " " + std::to_string(givens) + "\n";
  for (size_t i = 0; i < items_.size(); ++i) {
    auto& d = items_[i];
    if (d.kind != Derived::Given) continue;
    o += d.name + " " + static_cast<char>(d.sense) + " " + d.rhs.str() + " ";
    writeTerms(o, d.terms);
    o += "\n";
  }
  // The problem offset is not part of the certificate's objective.
  if (sol && obj) {
    o += "RTP range " + obj->str() + " " + obj->str() + "\nSOL 1\nbest ";
    std::vector<Term> t;
    for (size_t j = 0; j < sol->size(); ++j)
      if (!(*sol)[j].isZero()) t.push_back({static_cast<int>(j), (*sol)[j]});
    writeTerms(o, t);
    o += "\n";
  } else {
    o += "RTP infeas\nSOL 0\n";
  }
  o += "DER " + std::to_string(next - givens) + "\n";
  for (size_t i = 0; i < items_.size(); ++i) {
    auto& d = items_[i];
    if (d.kind == Derived::Given || !need[i]) continue;
    o += "d" + std::to_string(number[i]) + " " + static_cast<char>(d.sense) + " " + d.rhs.str() + " ";
    writeTerms(o, d.terms);
    if (d.kind == Derived::Asm) {
      o += " { asm } -1\n";
      continue;
    }
    if (d.kind == Derived::Uns) {
      o += " { uns " + std::to_string(number[d.a]) + " " + std::to_string(number[d.la]) + " " + std::to_string(number[d.b]) +
           " " + std::to_string(number[d.lb]) + " } -1\n";
      continue;
    }
    o += d.kind == Derived::Lin ? " { lin " : " { rnd ";
    o += std::to_string(d.parents.size());
    for (auto& [q, v] : d.parents) o += " " + std::to_string(number[q]) + " " + v.str();
    o += " } -1\n";
  }
  if (lines) *lines = static_cast<size_t>(next - givens);
  return o;
}

}  // namespace fg
