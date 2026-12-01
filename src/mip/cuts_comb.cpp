// Cover, clique and zero-half cuts, and the conflict graph of binary literals.
#include <algorithm>
#include <cmath>
#include <iterator>
#include <map>

#include "mip/state.hpp"

namespace fg {

// One side of a row as a knapsack sum g_k y_k <= room over literals of binaries, all other
// variables at the bound that helps most.
bool Mip::knapsack(int row, bool hi, Knapsack& k) const {
  const Row& r = rows_[row].exact;
  const Bound& side = hi ? r.hi : r.lo;
  if (!side) return false;
  k.gains.clear();
  Rational room = hi ? *side : -*side;
  for (auto& t : r.terms) {
    Rational a = hi ? t.v : -t.v;
    const Bound& b = a.sign() > 0 ? log_.loOf(t.col) : log_.hiOf(t.col);
    if (!b) return false;
    room -= a * *b;
    bool binary = isInt_[t.col] && log_.loOf(t.col) && log_.hiOf(t.col) && log_.loOf(t.col)->isZero() && log_.hiOf(t.col)->isOne();
    if (binary) k.gains.push_back({a.sign() > 0 ? 2 * t.col : 2 * t.col + 1, a.abs()});
  }
  k.room = room;
  return room.sign() >= 0;
}

int Mip::knapsackItem(int row, bool hi, const std::vector<std::pair<int, Rational>>& lits, const Rational& lambda,
                      int assumed, int assumedItem) {
  const GlobalRow& g = rows_[row];
  std::map<int, Rational> want;  // column -> coefficient in the result (<= form)
  for (auto& [l, c] : lits) want[l / 2] = l % 2 ? -c : c;
  Multipliers m{{hi ? g.idHi : g.idLo, hi ? lambda : -lambda}};
  if (assumed >= 0) want.erase(assumed / 2);
  std::map<int, Rational> have;
  for (auto& t : g.exact.terms) have[t.col] = (hi ? lambda : -lambda) * t.v;
  for (auto& [j, v] : want) have.try_emplace(j, Rational());
  for (auto& [j, v] : have) {
    auto it = want.find(j);
    Rational delta = (it == want.end() ? Rational() : it->second) - v;
    if (delta.isZero()) continue;
    if (assumed >= 0 && j == assumed / 2) {
      bool upper = log_.at(assumedItem).sense == Sense::Le;
      if (upper != (delta.sign() > 0)) return -1;
      m.push_back({assumedItem, delta});
      continue;
    }
    int id = delta.sign() > 0 ? log_.hiId(j) : log_.loId(j);
    if (id < 0) return -1;
    m.push_back({id, delta});
  }
  return log_.rnd(m, Sense::Le);
}

void Mip::buildEdges() {
  edges_.clear();
  edgeRow_.clear();
  edgeHi_.clear();
  adj_.assign(2 * static_cast<size_t>(n_), {});
  for (size_t r = 0; r < rows_.size(); ++r) {
    if (rows_[r].cut || rows_[r].terms.size() > 400) continue;
    for (bool hi : {true, false}) {
      Knapsack k;
      if (!knapsack(static_cast<int>(r), hi, k)) continue;
      auto gains = k.gains;
      std::stable_sort(gains.begin(), gains.end(), [](auto& a, auto& b) { return a.second > b.second; });
      for (size_t i = 0; i < gains.size(); ++i)
        for (size_t j = i + 1; j < gains.size(); ++j) {
          if (gains[i].second + gains[j].second <= k.room) break;
          if (edges_.size() >= 100000) return;
          int e = static_cast<int>(edges_.size());
          edges_.push_back({gains[i].first, gains[j].first});
          edgeRow_.push_back(static_cast<int>(r));
          edgeHi_.push_back(hi);
          adj_[gains[i].first].push_back({gains[j].first, e});
          adj_[gains[j].first].push_back({gains[i].first, e});
        }
    }
  }
}

int Mip::edgeItem(int a, int b, int edge) {
  Knapsack k;
  if (!knapsack(edgeRow_[edge], edgeHi_[edge] != 0, k)) return -1;
  Rational ga, gb;
  for (auto& [l, g] : k.gains) {
    if (l == a) ga = g;
    if (l == b) gb = g;
  }
  Rational mx = ga > gb ? ga : gb;
  if (mx.isZero()) return -1;
  return knapsackItem(edgeRow_[edge], edgeHi_[edge] != 0, {{a, Rational(1)}, {b, Rational(1)}}, mx.inverse(), -1, -1);
}

void Mip::separateClique(const std::vector<double>& x, std::vector<CutCand>& out) {
  if (edges_.empty()) return;
  auto val = [&](int l) { return l % 2 ? 1 - x[l / 2] : x[l / 2]; };
  std::vector<int> lits;
  for (int l = 0; l < 2 * n_; ++l)
    if (!adj_[l].empty() && val(l) > 1e-4) lits.push_back(l);
  std::stable_sort(lits.begin(), lits.end(), [&](int a, int b) { return val(a) > val(b); });
  if (lits.size() > 400) lits.resize(400);
  std::vector<std::map<int, int>> nb(lits.size());
  std::map<int, size_t> pos;
  for (size_t i = 0; i < lits.size(); ++i) pos[lits[i]] = i;
  for (size_t i = 0; i < lits.size(); ++i)
    for (auto [l, e] : adj_[lits[i]])
      if (pos.count(l)) nb[i].try_emplace(static_cast<int>(pos[l]), e);
  std::vector<std::vector<int>> seen;
  for (size_t s = 0; s < lits.size() && seen.size() < 40; ++s) {
    std::vector<int> K{static_cast<int>(s)};
    double sum = val(lits[s]);
    for (size_t i = 0; i < lits.size(); ++i) {
      if (i == s) continue;
      bool ok = std::all_of(K.begin(), K.end(), [&](int k) { return nb[k].count(static_cast<int>(i)) > 0; });
      if (!ok) continue;
      K.push_back(static_cast<int>(i));
      sum += val(lits[i]);
    }
    if (K.size() < 3 || sum < 1 + 1e-4) continue;
    auto key = K;
    std::sort(key.begin(), key.end());
    if (std::find(seen.begin(), seen.end(), key) != seen.end()) continue;
    seen.push_back(key);
    // Grow the inequality one literal at a time; each step is a split on the new literal.
    int mark = log_.size();
    int item = edgeItem(lits[K[0]], lits[K[1]], nb[K[0]].at(K[1]));
    for (size_t t = 2; t < K.size() && item >= 0; ++t) {
      int v = lits[K[t]];
      bool neg = v % 2;
      auto [le, ge] = log_.split({{v / 2, Rational(1)}}, Rational(0));
      int off = neg ? ge : le, on = neg ? le : ge;
      // y <= 0 and y >= 1 as multiples in <= form.
      int a = log_.lin({{item, Rational(1)}, {off, Rational(neg ? -1 : 1)}}, Sense::Le);
      Multipliers m;
      bool fine = true;
      for (size_t u = 0; u < t && fine; ++u) {
        int e = edgeItem(lits[K[u]], v, nb[K[u]].at(K[t]));
        if (e < 0) fine = false;
        else m.push_back({e, Rational(1)});
      }
      if (!fine) {
        item = -1;
        break;
      }
      long long excess = static_cast<long long>(t) - 1;
      m.push_back({on, Rational(neg ? excess : -excess)});
      int b = log_.lin(m, Sense::Le);
      const Derived &da = log_.at(a), &db = log_.at(b);
      std::vector<Term> terms = da.terms;
      Rational rhs = da.rhs > db.rhs ? da.rhs : db.rhs;
      item = neg ? log_.unsplit(b, le, a, ge, terms, Sense::Le, rhs) : log_.unsplit(a, le, b, ge, terms, Sense::Le, rhs);
    }
    if (item < 0) {
      log_.rollback(mark);
      continue;
    }
    size_t before = out.size();
    offer(item, x, kClique, out);
    if (out.size() == before) log_.rollback(mark);
  }
}

void Mip::separateCover(const std::vector<double>& x, std::vector<CutCand>& out) {
  auto val = [&](int l) { return l % 2 ? 1 - x[l / 2] : x[l / 2]; };
  for (size_t r = 0; r < rows_.size() && out.size() < 200; ++r) {
    if (rows_[r].lpIndex < 0 || rows_[r].cut || rows_[r].terms.size() > 300) continue;
    for (bool hi : {true, false}) {
      Knapsack k;
      if (!knapsack(static_cast<int>(r), hi, k) || k.gains.size() < 2) continue;
      std::vector<std::pair<int, Rational>> g = k.gains;
      std::stable_sort(g.begin(), g.end(), [&](auto& a, auto& b) {
        return (1 - val(a.first)) * b.second.toDouble() < (1 - val(b.first)) * a.second.toDouble();
      });
      std::vector<std::pair<int, Rational>> C;
      Rational weight;
      for (auto& e : g) {
        if (weight > k.room) break;
        if (e.second > k.room) continue;  // such a literal is simply fixed
        C.push_back(e);
        weight += e.second;
      }
      if (weight <= k.room) continue;
      // Minimal cover: drop what is not needed, least fractional value first.
      std::vector<size_t> ord(C.size());
      for (size_t i = 0; i < ord.size(); ++i) ord[i] = i;
      std::stable_sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return val(C[a].first) < val(C[b].first); });
      std::vector<char> drop(C.size(), 0);
      for (size_t i : ord)
        if (weight - C[i].second > k.room) {
          weight -= C[i].second;
          drop[i] = 1;
        }
      std::vector<std::pair<int, Rational>> M;
      double gap = 1;
      for (size_t i = 0; i < C.size(); ++i)
        if (!drop[i]) {
          M.push_back(C[i]);
          gap -= 1 - val(C[i].first);
        }
      if (gap < -0.5 || M.size() < 2) continue;
      int mark = log_.size();
      Rational amax;
      for (auto& e : M)
        if (e.second > amax) amax = e.second;
      std::vector<std::pair<int, Rational>> lits;
      for (auto& e : M) lits.push_back({e.first, Rational(1)});
      int item = knapsackItem(static_cast<int>(r), hi, lits, amax.inverse(), -1, -1);
      if (item < 0) {
        log_.rollback(mark);
        continue;
      }
      // Sequential lifting. The bound for y = 1 comes from the LP relaxation of the knapsack.
      std::map<int, Rational> gain(k.gains.begin(), k.gains.end());
      Rational rhs(static_cast<long long>(M.size()) - 1);
      std::vector<std::pair<int, Rational>> others;
      for (auto& e : k.gains)
        if (!std::any_of(M.begin(), M.end(), [&](auto& q) { return q.first == e.first; })) others.push_back(e);
      std::stable_sort(others.begin(), others.end(), [&](auto& a, auto& b) {
        if (val(a.first) != val(b.first)) return val(a.first) > val(b.first);
        return a.second > b.second;
      });
      int lifted = 0;
      for (auto& e : others) {
        if (lifted >= 25) break;
        Rational cap = k.room - e.second;
        if (cap.sign() < 0) continue;
        auto byRatio = lits;
        std::stable_sort(byRatio.begin(), byRatio.end(), [&](auto& a, auto& b) { return a.second * gain[b.first] > b.second * gain[a.first]; });
        Rational best, lambda;
        Rational left = cap;
        bool full = false;
        for (auto& [l, c] : byRatio) {
          if (gain[l] <= left) {
            left -= gain[l];
            best += c;
          } else {
            lambda = c / gain[l];
            best += lambda * left;
            full = true;
            break;
          }
        }
        if (!full) continue;
        Rational alpha = rhs - best.floor();
        if (alpha.sign() <= 0) continue;
        bool neg = e.first % 2;
        auto [le, ge] = log_.split({{e.first / 2, Rational(1)}}, Rational(0));
        int off = neg ? ge : le, on = neg ? le : ge;
        int inner = knapsackItem(static_cast<int>(r), hi, lits, lambda, e.first, on);
        if (inner < 0) continue;
        // y <= 0: old + alpha y <= rhs.   y = 1: old <= rhs - alpha, plus alpha (y <= 1).
        int a = log_.lin({{item, Rational(1)}, {off, neg ? -alpha : alpha}}, Sense::Le);
        int ub = neg ? log_.loId(e.first / 2) : log_.hiId(e.first / 2);
        int b = log_.lin({{inner, Rational(1)}, {ub, neg ? -alpha : alpha}}, Sense::Le);
        std::vector<Term> terms = log_.at(a).terms;
        Rational rr = log_.at(a).rhs > log_.at(b).rhs ? log_.at(a).rhs : log_.at(b).rhs;
        item = neg ? log_.unsplit(b, le, a, ge, terms, Sense::Le, rr) : log_.unsplit(a, le, b, ge, terms, Sense::Le, rr);
        lits.push_back({e.first, alpha});
        ++lifted;
      }
      size_t before = out.size();
      offer(item, x, kCover, out);
      if (out.size() == before) log_.rollback(mark);
    }
  }
}

// Sums of tight integral rows whose odd coefficients cancel modulo two, halved and rounded.
void Mip::separateZeroHalf(const std::vector<double>& x, std::vector<CutCand>& out) {
  struct Cand {
    int row;
    bool hi;
    std::vector<int> odd;  // fractional columns with an odd coefficient
    bool rhsOdd;
    double slack;
  };
  std::vector<Cand> cand;
  for (size_t r = 0; r < rows_.size(); ++r) {
    auto& g = rows_[r];
    if (g.lpIndex < 0 || g.terms.size() > 200) continue;
    bool ok = true;
    double act = 0;
    for (auto& t : g.exact.terms) {
      ok = ok && isInt_[t.col] && t.v.isInteger() && log_.loOf(t.col) && log_.loOf(t.col)->isInteger();
      if (!ok) break;
      act += t.v.toDouble() * x[t.col];
    }
    if (!ok) continue;
    for (bool hi : {true, false}) {
      const Bound& side = hi ? g.exact.hi : g.exact.lo;
      if (!side || !side->isInteger()) continue;
      if (hi == false && g.exact.hi && *g.exact.hi == *g.exact.lo) continue;
      double slack = std::fabs(act - side->toDouble());
      if (slack > 0.3) continue;
      Cand c{static_cast<int>(r), hi, {}, side->num().odd(), slack};
      for (auto& t : g.exact.terms) {
        if (!t.v.num().odd()) continue;
        bool atHi = std::fabs(x[t.col] - hi_[t.col]) < 1e-6 && hi_[t.col] < kInf, atLo = std::fabs(x[t.col] - lo_[t.col]) < 1e-6;
        if (atLo || atHi) {
          long long b = std::llround(atHi && !atLo ? hi_[t.col] : lo_[t.col]);
          if (b & 1) c.rhsOdd = !c.rhsOdd;
        } else {
          c.odd.push_back(t.col);
        }
      }
      std::sort(c.odd.begin(), c.odd.end());
      cand.push_back(std::move(c));
    }
  }
  if (cand.size() > 2000) cand.resize(2000);
  std::map<int, std::vector<int>> byCol;
  for (size_t i = 0; i < cand.size(); ++i)
    for (int j : cand[i].odd) byCol[j].push_back(static_cast<int>(i));
  for (size_t s = 0; s < cand.size() && out.size() < 200; ++s) {
    std::vector<int> odd = cand[s].odd, used{static_cast<int>(s)};
    bool rhsOdd = cand[s].rhsOdd;
    double slack = cand[s].slack;
    for (int round = 0; round < 8 && !odd.empty(); ++round) {
      int best = -1;
      size_t size = 1000000;
      for (int i : byCol[odd[0]]) {
        if (std::find(used.begin(), used.end(), i) != used.end() || cand[i].row == cand[s].row) continue;
        std::vector<int> sym;
        std::set_symmetric_difference(odd.begin(), odd.end(), cand[i].odd.begin(), cand[i].odd.end(), std::back_inserter(sym));
        if (sym.size() < size && slack + cand[i].slack < 0.9) {
          size = sym.size();
          best = i;
        }
      }
      if (best < 0 || size > 20) break;
      std::vector<int> sym;
      std::set_symmetric_difference(odd.begin(), odd.end(), cand[best].odd.begin(), cand[best].odd.end(), std::back_inserter(sym));
      odd = std::move(sym);
      rhsOdd = rhsOdd != cand[best].rhsOdd;
      slack += cand[best].slack;
      used.push_back(best);
    }
    if (!odd.empty() || !rhsOdd) continue;
    std::vector<SlackRow> agg;
    for (int i : used) agg.push_back({cand[i].row, Rational(cand[i].hi ? -1 : 1), cand[i].hi});
    int mark = log_.size();
    int id = mirCut(agg, x, Rational(2), nullptr);
    size_t before = out.size();
    if (id >= 0) offer(id, x, kZeroHalf, out);
    if (out.size() == before) log_.rollback(mark);
  }
}

}  // namespace fg
