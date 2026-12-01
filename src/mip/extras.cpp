#include "mip/extras.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "exact/exact_lp.hpp"
#include "lp/lp_solve.hpp"

namespace fg {

namespace {

Row cutRow(const LazyTour& t, const std::vector<char>& in) {
  Row r;
  r.lo = Rational(2);
  for (auto& e : t.edges)
    if (in[e.u] != in[e.v]) r.terms.push_back({e.col, Rational(1)});
  return r;
}

// Global minimum cut of the support graph (Stoer and Wagner).
double minimumCut(std::vector<std::vector<double>> w, std::vector<char>& side) {
  size_t n = w.size();
  std::vector<std::vector<int>> groups(n);
  for (size_t i = 0; i < n; ++i) groups[i] = {static_cast<int>(i)};
  std::vector<int> alive(n);
  std::iota(alive.begin(), alive.end(), 0);
  double best = 1e300;
  while (alive.size() > 1) {
    std::vector<double> key(n, 0);
    std::vector<char> added(n, 0);
    int prev = -1, last = -1;
    for (size_t k = 0; k < alive.size(); ++k) {
      int pick = -1;
      for (int v : alive)
        if (!added[v] && (pick < 0 || key[v] > key[pick])) pick = v;
      added[pick] = 1;
      prev = last;
      last = pick;
      for (int v : alive)
        if (!added[v]) key[v] += w[pick][v];
    }
    if (key[last] < best) {
      best = key[last];
      side.assign(n, 0);
      for (int v : groups[last]) side[v] = 1;
    }
    for (int v : alive) {
      if (v == prev || v == last) continue;
      w[prev][v] += w[last][v];
      w[v][prev] = w[prev][v];
    }
    groups[prev].insert(groups[prev].end(), groups[last].begin(), groups[last].end());
    alive.erase(std::find(alive.begin(), alive.end(), last));
  }
  return best;
}

}  // namespace

LazyCallback tourCallback(const std::vector<LazyTour>& tours) {
  return [tours](const std::vector<double>& x, bool integral) {
    std::vector<Row> out;
    for (auto& t : tours) {
      int n = static_cast<int>(t.nodes.size());
      std::vector<int> root(n);
      std::iota(root.begin(), root.end(), 0);
      auto find = [&](int v) {
        while (root[v] != v) v = root[v] = root[root[v]];
        return v;
      };
      for (auto& e : t.edges)
        if (x[e.col] > (integral ? 0.5 : 1e-6)) root[find(e.u)] = find(e.v);
      std::vector<int> reps;
      for (int v = 0; v < n; ++v)
        if (find(v) == v) reps.push_back(v);
      if (reps.size() > 1) {
        for (int r : reps) {
          std::vector<char> in(n, 0);
          for (int v = 0; v < n; ++v) in[v] = find(v) == r;
          out.push_back(cutRow(t, in));
          if (reps.size() == 2) break;  // the two sides give the same constraint
        }
      } else if (!integral && n > 3) {
        std::vector<std::vector<double>> w(n, std::vector<double>(n, 0));
        for (auto& e : t.edges) {
          w[e.u][e.v] += x[e.col];
          w[e.v][e.u] += x[e.col];
        }
        std::vector<char> side;
        if (minimumCut(w, side) < 2 - 1e-4) out.push_back(cutRow(t, side));
      }
    }
    return out;
  };
}

// The linear master is solved exactly, so the duals given to pricing are exact and the stopping
// test is a theorem rather than a tolerance.
ColumnGenerationResult generateColumns(const Model& model, int maxRounds) {
  ColumnGenerationResult res;
  res.master = model.problem;
  Problem& mp = res.master;
  // While the master is infeasible, columns are priced against its Farkas multipliers instead.
  auto relaxed = [&] {
    Problem q = mp;
    for (auto& c : q.cols) c.integer = false;
    return q;
  };
  for (res.rounds = 1; res.rounds <= maxRounds; ++res.rounds) {
    Problem q = relaxed();
    LpData d = LpData::from(q);
    LpOptions lo;
    lo.presolve = false;
    LpResult fl = solveLp(d, lo);
    ExactLp e = ExactLp::from(q);
    ExactResult ex = solveExact(e, fl.basis, 20000);
    if (ex.status != Status::Optimal && ex.status != Status::Infeasible) return res;
    bool phase1 = ex.status == Status::Infeasible;
    const std::vector<Rational>& y = phase1 ? ex.farkas : ex.y;
    int added = 0;
    for (auto& g : model.generators) {
      Problem pr = g.pricing;
      pr.maximize = false;
      for (auto& c : pr.cols) c.cost = Rational();
      Rational constant;
      Rational sign(mp.maximize ? -1 : 1);
      if (!phase1) {
        for (auto& t : g.cost) pr.cols[t.col].cost += sign * t.v;
        constant = sign * g.costConstant;
      }
      for (auto& en : g.entries) {
        for (auto& t : en.terms) pr.cols[t.col].cost -= y[en.row] * t.v;
        constant -= y[en.row] * en.constant;
      }
      pr.offset = constant;
      MipOptions mo;
      mo.symmetry = false;
      MipResult r = solveMip(pr, mo);
      if (r.status != MipResult::Status::Optimal) continue;
      if (r.obj.sign() >= 0) continue;
      Rational cost = g.costConstant;
      for (auto& t : g.cost) cost += t.v * r.x[t.col];
      int j = mp.addCol(g.name + "[" + std::to_string(++res.columns) + "]", cost, Rational(0), std::nullopt, g.integer);
      for (auto& en : g.entries) {
        Rational v = en.constant;
        for (auto& t : en.terms) v += t.v * r.x[t.col];
        if (!v.isZero()) mp.rows[en.row].terms.push_back({j, v});
      }
      ++added;
    }
    if (added == 0) {
      res.infeasible = phase1;
      res.converged = true;
      if (!phase1) res.lpBound = mp.maximize ? -ex.obj : ex.obj;
      return res;
    }
  }
  return res;
}

namespace {

// All integer points of a small box that satisfy the rows and have objective at most the limit.
class PointLister {
 public:
  PointLister(const Problem& p, const Rational& cap, size_t limit) : p_(p), limit_(limit) {
    rows_ = p.rows;
    Row obj;
    obj.hi = cap - p.offset;
    for (size_t j = 0; j < p.cols.size(); ++j)
      if (!p.cols[j].cost.isZero()) obj.terms.push_back({static_cast<int>(j), p.cols[j].cost});
    rows_.push_back(std::move(obj));
    x_.resize(p.cols.size());
  }
  bool run(std::vector<std::vector<Rational>>& out) {
    out_ = &out;
    return go(0);
  }

 private:
  bool go(size_t j) {
    if (++steps_ > 2'000'000) return false;
    // Activity bounds with the first j variables fixed.
    for (auto& r : rows_) {
      Rational mn, mx;
      for (auto& t : r.terms) {
        auto& c = p_.cols[t.col];
        bool set = static_cast<size_t>(t.col) < j;
        mn += t.v * (set ? x_[t.col] : t.v.sign() > 0 ? *c.lo : *c.hi);
        mx += t.v * (set ? x_[t.col] : t.v.sign() > 0 ? *c.hi : *c.lo);
      }
      if ((r.hi && mn > *r.hi) || (r.lo && mx < *r.lo)) return true;
    }
    if (j == p_.cols.size()) {
      out_->push_back(x_);
      return out_->size() <= limit_;
    }
    for (Rational v = p_.cols[j].lo->ceil(); v <= *p_.cols[j].hi; v += Rational(1)) {
      x_[j] = v;
      if (!go(j + 1)) return false;
    }
    return true;
  }
  const Problem& p_;
  size_t limit_, steps_ = 0;
  std::vector<Row> rows_;
  std::vector<Rational> x_;
  std::vector<std::vector<Rational>>* out_ = nullptr;
};

}  // namespace

bool enumerateColumns(const Model& model, ColumnGenerationResult& g, const Rational& gap, size_t limit) {
  Problem q = g.master;
  for (auto& c : q.cols) c.integer = false;
  LpData d = LpData::from(q);
  LpOptions lo;
  lo.presolve = false;
  ExactResult ex = solveExact(ExactLp::from(q), solveLp(d, lo).basis, 20000);
  if (ex.status != Status::Optimal) return false;
  Rational sign(q.maximize ? -1 : 1);
  for (auto& gen : model.generators) {
    if (!gen.integer) return false;
    Problem pr = gen.pricing;
    pr.maximize = false;
    for (auto& c : pr.cols) {
      if (!c.integer || !c.lo || !c.hi) return false;
      c.cost = Rational();
    }
    for (auto& t : gen.cost) pr.cols[t.col].cost += sign * t.v;
    pr.offset = sign * gen.costConstant;
    for (auto& en : gen.entries) {
      for (auto& t : en.terms) pr.cols[t.col].cost -= ex.y[en.row] * t.v;
      pr.offset -= ex.y[en.row] * en.constant;
    }
    std::vector<std::vector<Rational>> points;
    if (!PointLister(pr, gap, limit).run(points)) return false;
    for (auto& x : points) {
      Rational cost = gen.costConstant;
      for (auto& t : gen.cost) cost += t.v * x[t.col];
      int j = g.master.addCol(gen.name + "[" + std::to_string(++g.columns) + "]", cost, Rational(0), std::nullopt, true);
      for (auto& en : gen.entries) {
        Rational v = en.constant;
        for (auto& t : en.terms) v += t.v * x[t.col];
        if (!v.isZero()) g.master.rows[en.row].terms.push_back({j, v});
      }
    }
  }
  return true;
}

}  // namespace fg
