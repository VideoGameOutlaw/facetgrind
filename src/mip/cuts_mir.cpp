// Mixed-integer rounding with a machine-checkable split derivation. Gomory mixed-integer cuts,
// aggregated MIR cuts and flow covers are all produced by mirCut from different aggregations.
#include <algorithm>
#include <cmath>
#include <map>

#include "mip/state.hpp"

namespace fg {

const char* cutName(unsigned k) {
  static const char* names[] = {"gomory", "mir", "cover", "flowcover", "clique", "zerohalf"};
  return k < kCutKinds ? names[k] : "?";
}

double Mip::violation(int id, const std::vector<double>& x, double* norm) const {
  const Derived& d = log_.at(id);
  double a = -d.rhs.toDouble(), q = 0;
  for (auto& t : d.terms) {
    double v = t.v.toDouble();
    a += v * x[t.col];
    q += v * v;
  }
  if (norm) *norm = std::sqrt(q);
  return d.sense == Sense::Ge ? -a : a;
}

void Mip::offer(int id, const std::vector<double>& x, unsigned kind, std::vector<CutCand>& out) {
  double norm = 0;
  double v = violation(id, x, &norm);
  if (norm < 1e-9 || v < 1e-5 || v / norm < 1e-4) return;
  id = tidy(id, x);
  if (id < 0) return;
  v = violation(id, x, &norm);
  if (norm < 1e-9 || v / norm < 1e-4) return;
  ++st_.cutsFound[kind];
  out.push_back({id, v / norm, kind});
}

// Cuts with long coefficients are rewritten on a common binary grid with the help of variable
// bounds, and the right-hand side is rounded outwards. This keeps later aggregations short.
// Returns -1 when the cut is numerically unattractive.
int Mip::tidy(int id, const std::vector<double>& x) {
  const Derived d = log_.at(id);
  double mx = 0, mn = 1e300;
  bool rough = d.rhs.bits() > 40;
  for (auto& t : d.terms) {
    double v = std::fabs(t.v.toDouble());
    mx = std::max(mx, v);
    mn = std::min(mn, v);
    rough = rough || t.v.bits() > 24;
  }
  if (mx == 0) return -1;
  rough = rough || mn < 1e-4 * mx;
  if (rough) {
    if (d.sense != Sense::Ge) return -1;
    double unit = std::ldexp(1.0, std::ilogb(mx) - 14);
    if (unit < 1e-9 || unit > 1e6) return -1;
    Multipliers m{{id, Rational(1)}};
    for (auto& t : d.terms) {
      double q = t.v.toDouble() / unit;
      Rational down = Rational::fromDouble(std::floor(q) * unit), up = Rational::fromDouble(std::ceil(q) * unit);
      if (t.v == down || t.v == up) continue;
      // In a >= cut a coefficient may grow at a lower bound or shrink at an upper bound.
      const Bound &lo = log_.loOf(t.col), &hi = log_.hiOf(t.col);
      bool useLo = lo && (!hi || x[t.col] - lo->toDouble() <= hi->toDouble() - x[t.col]);
      if (!useLo && !hi) return -1;
      m.push_back({useLo ? log_.loId(t.col) : log_.hiId(t.col), (useLo ? up : down) - t.v});
    }
    id = log_.lin(m, Sense::Ge);
    Rational r = log_.at(id).rhs;
    double q = std::floor(r.toDouble() / unit);
    Rational weak = Rational::fromDouble(q * unit);
    if (weak > r) weak -= Rational::fromDouble(unit);
    if (weak != r) id = log_.weaken(id, weak);
  }
  const Derived& c = log_.at(id);
  mx = 0;
  mn = 1e300;
  for (auto& t : c.terms) {
    if (t.v.bits() > 60) return -1;
    double v = std::fabs(t.v.toDouble());
    mx = std::max(mx, v);
    mn = std::min(mn, v);
  }
  if (c.terms.empty() || mx > 1e6 * mn) return -1;
  return id;
}

// The aggregation sum mult * row is written over shifted variables t >= 0 (structurals measured
// from a bound, row slacks measured from the given side), divided by scale, and rounded.
int Mip::mirCut(const std::vector<SlackRow>& agg, const std::vector<double>& x, const Rational& scale,
                const std::vector<char>* atUpper) {
  struct Var {
    int boundItem;                // item that proves t >= 0
    bool hi;                      // t = bound - expr
    const std::vector<Term>* expr;
    Rational bound, coef;
    bool integer;
    std::vector<Term> own;
  };
  std::map<int, Rational> sum;
  std::vector<Var> vars;
  Multipliers equations;  // the shifted form is an identity up to these rows
  Rational rhs;  // of the >= form over t
  for (auto& s : agg) {
    const GlobalRow& g = rows_[s.row];
    Rational mult = s.mult / scale;
    if (mult.isZero()) continue;
    for (auto& t : g.exact.terms) sum[t.col] += mult * t.v;
    bool eq = g.exact.lo && g.exact.hi && *g.exact.lo == *g.exact.hi;
    const Bound& side = s.hi ? g.exact.hi : g.exact.lo;
    if (!side) return -1;
    rhs += mult * *side;
    if (eq) {
      equations.push_back({g.idLo, mult});
      continue;
    }
    bool allInt = side->isInteger();
    for (auto& t : g.exact.terms) allInt = allInt && isInt_[t.col] && t.v.isInteger();
    Var v;
    v.boundItem = s.hi ? g.idHi : g.idLo;
    v.hi = s.hi;
    v.expr = &g.exact.terms;
    v.bound = *side;
    v.coef = s.hi ? mult : -mult;  // row = lo + t or hi - t, moved to the left
    v.integer = allInt;
    vars.push_back(std::move(v));
  }
  for (auto& [j, a] : sum) {
    if (a.isZero()) continue;
    const Bound &lo = log_.loOf(j), &hi = log_.hiOf(j);
    if (!lo && !hi) return -1;
    bool up = !lo;
    if (lo && hi) {
      double l = lo->toDouble(), h = hi->toDouble();
      up = atUpper ? (*atUpper)[j] != 0 : h - x[j] < x[j] - l;
    }
    Var v;
    v.boundItem = up ? log_.hiId(j) : log_.loId(j);
    v.hi = up;
    v.bound = up ? *hi : *lo;
    v.integer = isInt_[j] && v.bound.isInteger();
    v.coef = up ? -a : a;
    rhs -= a * v.bound;
    v.own = {{j, Rational(1)}};
    v.expr = nullptr;
    vars.push_back(std::move(v));
  }
  for (auto& v : vars)
    if (!v.expr) v.expr = &v.own;
  if (rhs.bits() > 400) return -1;
  Rational f0 = rhs.fractional();
  double f0d = f0.toDouble();
  if (f0d < 0.01 || f0d > 0.99) return -1;
  Rational fl = rhs.floor();
  Rational inv = f0.inverse(), g0 = (Rational(1) - f0) * inv;
  // The split: z = sum p t over integer variables, z <= floor(rhs) or z >= floor(rhs) + 1.
  std::map<int, Rational> z;
  Rational zshift;
  std::vector<Rational> p(vars.size()), coef(vars.size());
  for (size_t k = 0; k < vars.size(); ++k) {
    auto& v = vars[k];
    if (v.integer) {
      Rational f = v.coef.fractional();
      bool upRound = f >= f0;
      Rational fa = v.coef.floor();
      p[k] = upRound ? fa + Rational(1) : fa;
      coef[k] = upRound ? fa + Rational(1) : fa + f * inv;
      if (p[k].isZero()) continue;
      Rational s = v.hi ? -p[k] : p[k];  // t = expr - bound or bound - expr
      for (auto& t : *v.expr) z[t.col] += s * t.v;
      zshift += s * v.bound;
    } else if (v.coef.sign() > 0) {
      coef[k] = v.coef * inv;
    }
  }
  std::vector<Term> zt;
  for (auto& [j, a] : z)
    if (!a.isZero()) zt.push_back({j, a});
  if (zt.empty()) return -1;
  Rational k0 = fl + zshift;
  if (!k0.isInteger()) return -1;
  int mark = log_.size();
  auto [down, up] = log_.split(zt, k0);
  Multipliers hiCase{{up, Rational(1)}}, loCase{{down, -g0}};
  for (auto& [id, mult] : equations) loCase.push_back({id, mult * inv});
  for (size_t k = 0; k < vars.size(); ++k) {
    auto& v = vars[k];
    Rational a = coef[k] - p[k];
    Rational b = coef[k] - v.coef * inv + g0 * p[k];
    if (a.sign() < 0 || b.sign() < 0) {
      log_.rollback(mark);
      return -1;
    }
    if (!a.isZero()) hiCase.push_back({v.boundItem, v.hi ? -a : a});
    if (!b.isZero()) loCase.push_back({v.boundItem, v.hi ? -b : b});
  }
  int ia = log_.lin(loCase), ib = log_.lin(hiCase);
  const Derived &da = log_.at(ia), &db = log_.at(ib);
  bool same = da.terms.size() == db.terms.size() && da.rhs == db.rhs;
  for (size_t k = 0; same && k < da.terms.size(); ++k)
    same = da.terms[k].col == db.terms[k].col && da.terms[k].v == db.terms[k].v;
  if (!same || da.terms.empty()) {
    log_.rollback(mark);
    return -1;
  }
  std::vector<Term> terms = da.terms;
  Rational r = da.rhs;
  return log_.unsplit(ia, down, ib, up, terms, Sense::Ge, r);
}

void Mip::separateGomory(Simplex& sx, const std::vector<double>& x, std::vector<CutCand>& out) {
  const auto& heads = sx.heads();
  std::vector<std::pair<double, int>> order;
  for (int s = 0; s < sx.rows(); ++s) {
    int j = heads[s];
    if (j >= n_ || !isInt_[j]) continue;
    double f = x[j] - std::floor(x[j]);
    if (f < 0.02 || f > 0.98) continue;
    order.push_back({-std::min(f, 1 - f), s});
  }
  std::sort(order.begin(), order.end());
  if (order.size() > 40) order.resize(40);
  std::vector<char> atUpper(n_, 0);
  auto at = sx.basis().at;
  for (int j = 0; j < n_; ++j)
    atUpper[j] = at[j] == At::Upper || (at[j] == At::Basic && hi_[j] < kInf && hi_[j] - x[j] < x[j] - lo_[j]);
  std::vector<double> rho;
  for (auto [merit, s] : order) {
    sx.tableauRow(s, rho);
    // Multipliers over a common denominator keep the exact numbers short: a small one that fits
    // them all if there is one, a power of two otherwise.
    std::vector<std::pair<int, double>> nz;
    for (int i = 0; i < sx.rows(); ++i)
      if (std::fabs(rho[i]) > 1e-9) nz.push_back({i, rho[i]});
    if (nz.empty() || nz.size() > 300) continue;
    long long fit = 0;
    for (long long den = 1; den <= 500 && fit == 0; ++den)
      if (std::all_of(nz.begin(), nz.end(), [&](auto& e) {
            double v = e.second * static_cast<double>(den);
            return std::fabs(v - std::round(v)) < 1e-8 * static_cast<double>(den);
          }))
        fit = den;
    for (long long den : {fit, 1LL << 16}) {
      if (den == 0) continue;
      std::vector<SlackRow> agg;
      for (auto [i, v] : nz) {
        double q = std::round(v * static_cast<double>(den));
        if (std::fabs(q) > 1e15 || q == 0) continue;
        int g = lpRows_[i];
        bool hi = at[n_ + i] == At::Upper || (at[n_ + i] == At::Basic && rows_[g].lo <= -kInf);
        agg.push_back({g, Rational::ratio(static_cast<long long>(q), den), hi});
      }
      if (agg.empty()) continue;
      int mark = log_.size();
      bool got = false;
      for (int sgn : {1, -1}) {
        int id = mirCut(agg, x, Rational(sgn), &atUpper);
        if (id < 0) continue;
        size_t before = out.size();
        offer(id, x, kGomory, out);
        got |= out.size() > before;
      }
      if (got) break;
      log_.rollback(mark);
    }
  }
}

// Rows are aggregated along fractional continuous variables; several divisors and both
// complementations are tried. With flow set, variable upper bounds are substituted as well.
void Mip::separateMir(const std::vector<double>& x, std::vector<CutCand>& out, bool flow) {
  // Variable upper bound rows: y - u x <= 0 with y continuous, x binary.
  std::vector<int> vub(n_, -1);
  if (flow) {
    for (size_t r = 0; r < rows_.size(); ++r) {
      auto& g = rows_[r];
      if (g.cut || g.terms.size() != 2) continue;
      for (int k = 0; k < 2; ++k) {
        int y = g.terms[k].first, b = g.terms[1 - k].first;
        if (isInt_[y] || !isInt_[b] || lo_[b] != 0 || hi_[b] != 1) continue;
        double cy = g.terms[k].second, cb = g.terms[1 - k].second;
        bool le = g.hi < kInf && g.hi == 0 && cy > 0 && cb < 0, ge = g.lo > -kInf && g.lo == 0 && cy < 0 && cb > 0;
        if (le || ge) vub[y] = static_cast<int>(r);
      }
    }
  }
  long tries = 0;
  for (size_t r = 0; r < rows_.size() && out.size() < 200; ++r) {
    if (rows_[r].lpIndex < 0 || rows_[r].cut || rows_[r].terms.size() > 200) continue;
    std::vector<SlackRow> agg;
    std::vector<char> used(rows_.size(), 0);
    auto activity = [&](int g) {
      double a = 0;
      for (auto [j, v] : rows_[g].terms) a += v * x[j];
      return a;
    };
    auto side = [&](int g) {
      double a = activity(g);
      return rows_[g].lo <= -kInf || (rows_[g].hi < kInf && rows_[g].hi - a < a - rows_[g].lo);
    };
    {
      double a = activity(static_cast<int>(r));
      bool hi = side(static_cast<int>(r));
      double slack = hi ? rows_[r].hi - a : a - rows_[r].lo;
      double norm = 0;
      for (auto [j, v] : rows_[r].terms) norm = std::max(norm, std::fabs(v));
      if (slack > 0.1 * norm + 1e-6) continue;
      agg.push_back({static_cast<int>(r), Rational(1), hi});
      used[r] = 1;
    }
    for (int depth = 0; depth < (flow ? 1 : 4); ++depth) {
      std::map<int, Rational> sum;
      for (auto& s : agg)
        for (auto& t : rows_[s.row].exact.terms) sum[t.col] += s.mult * t.v;
      std::vector<SlackRow> cur = agg;
      if (flow) {
        bool any = false;
        for (auto& [j, a] : sum)
          if (vub[j] >= 0 && !used[vub[j]] && x[j] > 1e-6) {
            auto& g = rows_[vub[j]];
            Rational cy;
            for (auto& t : g.exact.terms)
              if (t.col == j) cy = t.v;
            cur.push_back({vub[j], -a / cy, g.hi < kInf});
            any = true;
          }
        if (!any) break;
      }
      // Divisors: coefficients of integer variables strictly between their bounds.
      std::map<int, Rational> tot;
      for (auto& s : cur)
        for (auto& t : rows_[s.row].exact.terms) tot[t.col] += s.mult * t.v;
      std::vector<std::pair<double, Rational>> divisors;
      for (auto& [j, a] : tot) {
        if (!isInt_[j] || a.isZero()) continue;
        double d = std::min(x[j] - lo_[j], hi_[j] - x[j]);
        if (d > 1e-6) divisors.push_back({-d, a.abs()});
      }
      std::stable_sort(divisors.begin(), divisors.end(), [](auto& a, auto& b) { return a.first < b.first; });
      std::vector<Rational> tried;
      for (auto& [k, delta] : divisors) {
        if (tried.size() >= 4 || ++tries > 3000) break;
        if (std::find(tried.begin(), tried.end(), delta) != tried.end()) continue;
        tried.push_back(delta);
        for (int sgn : {1, -1}) {
          auto c2 = cur;
          for (auto& s : c2)
            if (sgn < 0) s.mult = -s.mult;
          int mark = log_.size();
          int id = mirCut(c2, x, delta, nullptr);
          if (id < 0) continue;
          size_t before = out.size();
          offer(id, x, flow ? kFlowCover : kMir, out);
          if (out.size() == before) log_.rollback(mark);
        }
      }
      if (flow) break;
      // Next row: cancel the continuous variable furthest from its bounds.
      int best = -1, bestRow = -1;
      double far = 1e-6;
      for (auto& [j, a] : sum) {
        if (isInt_[j] || a.isZero()) continue;
        double d = std::min(x[j] - lo_[j], hi_[j] - x[j]);
        if (d <= far) continue;
        for (auto [g, v] : colRows_[j]) {
          if (used[g] || rows_[g].lpIndex < 0 || rows_[g].cut) continue;
          double a2 = activity(g);
          bool hi = side(g);
          if ((hi ? rows_[g].hi - a2 : a2 - rows_[g].lo) > 1e-6) continue;
          far = d;
          best = j;
          bestRow = g;
          break;
        }
      }
      if (best < 0) break;
      Rational c;
      for (auto& t : rows_[bestRow].exact.terms)
        if (t.col == best) c = t.v;
      agg.push_back({bestRow, -sum[best] / c, side(bestRow)});
      used[bestRow] = 1;
    }
  }
}

}  // namespace fg
