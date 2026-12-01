#include "net/network.hpp"

#include <algorithm>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

#include "io/formats.hpp"

namespace fg {

namespace {

constexpr int64_t kUnlimited = INT64_MAX / 4;

// Spanning tree basis with an artificial root. The tree is kept strongly feasible, so degenerate
// pivots cannot cycle.
class Solver {
 public:
  explicit Solver(const FlowNetwork& g) : g_(g), n_(static_cast<int>(g.supply.size())), m_(static_cast<int>(g.arcs.size())) {
    int64_t maxCost = 1;
    for (auto& a : g.arcs) maxCost = std::max(maxCost, std::abs(a.cost));
    big_ = (maxCost + 1) * (n_ + 1);
    std::vector<int64_t> b = g.supply;
    for (auto& a : g.arcs) {
      from_.push_back(a.from);
      to_.push_back(a.to);
      cost_.push_back(a.cost);
      cap_.push_back(a.capacity < 0 ? kUnlimited : a.capacity - a.lower);
      flow_.push_back(0);
      state_.push_back(1);  // 1: at lower, -1: at upper, 0: in the tree
      b[a.from] -= a.lower;
      b[a.to] += a.lower;
    }
    root_ = n_;
    parent_.assign(n_ + 1, -1);
    pred_.assign(n_ + 1, -1);
    depth_.assign(n_ + 1, 0);
    pot_.assign(n_ + 1, 0);
    child_.assign(n_ + 1, -1);
    next_.assign(n_ + 1, -1);
    prev_.assign(n_ + 1, -1);
    for (int v = 0; v < n_; ++v) {
      bool out = b[v] >= 0;
      from_.push_back(out ? v : root_);
      to_.push_back(out ? root_ : v);
      cost_.push_back(big_);
      cap_.push_back(kUnlimited);
      flow_.push_back(out ? b[v] : -b[v]);
      state_.push_back(0);
      parent_[v] = root_;
      pred_[v] = m_ + v;
      depth_[v] = 1;
      pot_[v] = out ? -big_ : big_;  // reduced cost of the tree arc is zero
      link(v, root_);
    }
  }

  FlowResult run() {
    FlowResult r;
    int block = std::max(20, static_cast<int>(m_ / 20 + 1));
    int at = 0;
    for (;;) {
      // Block search for an entering arc.
      int enter = -1;
      int64_t best = 0;
      int seen = 0;
      for (int k = 0; k < m_; ++k) {
        int e = at;
        at = at + 1 == m_ ? 0 : at + 1;
        int64_t rc = state_[e] * (cost_[e] + pot_[from_[e]] - pot_[to_[e]]);
        if (rc < best) {
          best = rc;
          enter = e;
        }
        if (++seen >= block && enter >= 0) break;
        if (seen >= block) seen = 0;
      }
      if (enter < 0) break;
      if (!pivot(enter, r)) {
        r.status = FlowResult::Status::Unbounded;
        fill(r);
        return r;
      }
      ++r.pivots;
    }
    r.status = FlowResult::Status::Optimal;
    for (int v = 0; v < n_; ++v)
      if (flow_[m_ + v] > 0) r.status = FlowResult::Status::Infeasible;
    fill(r);
    if (r.status == FlowResult::Status::Infeasible) {
      // Nodes with very low potential still push artificial flow: they form a cut.
      std::vector<int64_t> p(pot_.begin(), pot_.end() - 1);
      for (int v = 0; v < n_; ++v)
        if (p[v] - pot_[root_] < -big_ / 2) r.witness.push_back(v);
      if (!cutProves(r.witness)) {
        r.witness.clear();
        for (int v = 0; v < n_; ++v)
          if (p[v] - pot_[root_] <= big_ / 2) r.witness.push_back(v);
      }
    }
    return r;
  }

 private:
  void link(int v, int p) {
    prev_[v] = -1;
    next_[v] = child_[p];
    if (child_[p] >= 0) prev_[child_[p]] = v;
    child_[p] = v;
  }
  void unlink(int v, int p) {
    if (prev_[v] >= 0) next_[prev_[v]] = next_[v];
    else child_[p] = next_[v];
    if (next_[v] >= 0) prev_[next_[v]] = prev_[v];
  }

  bool cutProves(const std::vector<int>& set) const {
    std::vector<char> in(n_, 0);
    for (int v : set) in[v] = 1;
    __int128 supply = 0, room = 0;
    for (int v : set) supply += g_.supply[v];
    for (auto& a : g_.arcs) {
      if (in[a.from] && !in[a.to]) {
        if (a.capacity < 0) return false;
        room += a.capacity;
      }
      if (!in[a.from] && in[a.to]) room -= a.lower;
    }
    return supply > room;
  }

  bool pivot(int e, FlowResult& r) {
    // Flow is pushed along the cycle in the direction of u -> v through the entering arc.
    int u = state_[e] > 0 ? from_[e] : to_[e], v = state_[e] > 0 ? to_[e] : from_[e];
    int a = u, b = v;
    while (a != b) {
      if (depth_[a] >= depth_[b]) a = parent_[a];
      else b = parent_[b];
    }
    int join = a;
    int64_t delta = cap_[e];
    int leaveNode = -1;
    bool leaveOnU = false;
    // From the join down to u the push follows tree arcs parent -> node.
    for (int w = u; w != join; w = parent_[w]) {
      int t = pred_[w];
      int64_t room = to_[t] == w ? cap_[t] - flow_[t] : flow_[t];
      if (to_[t] == w && cap_[t] >= kUnlimited) room = kUnlimited;
      if (room < delta) {
        delta = room;
        leaveNode = w;
        leaveOnU = true;
      }
    }
    // Ties go to the last blocking arc met on the way from the join around the cycle.
    for (int w = v; w != join; w = parent_[w]) {
      int t = pred_[w];
      int64_t room = from_[t] == w ? cap_[t] - flow_[t] : flow_[t];
      if (from_[t] == w && cap_[t] >= kUnlimited) room = kUnlimited;
      if (room <= delta && room < kUnlimited) {
        delta = room;
        leaveNode = w;
        leaveOnU = false;
      }
    }
    if (delta >= kUnlimited) {
      if (e < m_) r.witness.push_back(e);
      for (int w = u; w != join; w = parent_[w]) r.witness.push_back(pred_[w]);
      for (int w = v; w != join; w = parent_[w]) r.witness.push_back(pred_[w]);
      return false;
    }
    if (delta != 0) {
      flow_[e] += state_[e] * delta;
      for (int w = u; w != join; w = parent_[w]) flow_[pred_[w]] += to_[pred_[w]] == w ? delta : -delta;
      for (int w = v; w != join; w = parent_[w]) flow_[pred_[w]] += from_[pred_[w]] == w ? delta : -delta;
    }
    if (leaveNode < 0) {
      state_[e] = -state_[e];
      return true;
    }
    int out = pred_[leaveNode];
    state_[out] = flow_[out] == 0 ? 1 : -1;
    state_[e] = 0;
    // Re-hang the subtree below the leaving arc from the entering one.
    int inner = leaveOnU ? u : v, outer = leaveOnU ? v : u;
    int w = inner, newParent = outer, newPred = e;
    for (;;) {
      int oldParent = parent_[w], oldPred = pred_[w];
      unlink(w, oldParent);
      parent_[w] = newParent;
      pred_[w] = newPred;
      link(w, newParent);
      if (w == leaveNode) break;
      newParent = w;
      newPred = oldPred;
      w = oldParent;
    }
    stack_.assign(1, inner);
    while (!stack_.empty()) {
      int x = stack_.back();
      stack_.pop_back();
      int p = parent_[x], t = pred_[x];
      depth_[x] = depth_[p] + 1;
      pot_[x] = from_[t] == x ? pot_[p] - cost_[t] : pot_[p] + cost_[t];
      for (int c = child_[x]; c >= 0; c = next_[c]) stack_.push_back(c);
    }
    return true;
  }

  void fill(FlowResult& r) {
    r.cost = 0;
    for (int e = 0; e < m_; ++e) {
      r.flow.push_back(flow_[e] + g_.arcs[e].lower);
      r.cost += static_cast<__int128>(r.flow.back()) * g_.arcs[e].cost;
    }
    r.potential.assign(pot_.begin(), pot_.end() - 1);
  }

  const FlowNetwork& g_;
  int n_, m_, root_;
  int64_t big_;
  std::vector<int> from_, to_;
  std::vector<int64_t> cost_, cap_, flow_, pot_;
  std::vector<int> state_, parent_, pred_, depth_, child_, next_, prev_, stack_;
};

}  // namespace

FlowResult solveFlow(const FlowNetwork& g) {
  FlowResult r;
  __int128 total = 0;
  for (int64_t s : g.supply) total += s;
  for (auto& a : g.arcs)
    if (a.capacity >= 0 && a.capacity < a.lower) return r;
  if (total != 0) {
    for (size_t v = 0; v < g.supply.size(); ++v) r.witness.push_back(static_cast<int>(v));
    return r;
  }
  r = Solver(g).run();
  if (r.status != FlowResult::Status::Unbounded) return r;
  // The cycle was found while artificial arcs may still carry flow: settle feasibility by itself.
  FlowNetwork free = g;
  for (auto& a : free.arcs) a.cost = 0;
  FlowResult f = Solver(free).run();
  if (f.status == FlowResult::Status::Infeasible) return f;
  r.flow = f.flow;
  return r;
}

std::string checkFlow(const FlowNetwork& g, const FlowResult& r) {
  size_t n = g.supply.size();
  if (r.status == FlowResult::Status::Infeasible) {
    for (auto& a : g.arcs)
      if (a.capacity >= 0 && a.capacity < a.lower) return {};
    std::vector<char> in(n, 0);
    __int128 supply = 0, room = 0;
    for (int v : r.witness) {
      in[v] = 1;
      supply += g.supply[v];
    }
    if (r.witness.size() == n) return supply != 0 ? "" : "the cut proves nothing";
    for (auto& a : g.arcs) {
      if (in[a.from] && !in[a.to]) {
        if (a.capacity < 0) return "an unlimited arc leaves the cut";
        room += a.capacity;
      }
      if (!in[a.from] && in[a.to]) room -= a.lower;
    }
    return supply > room ? "" : "the cut proves nothing";
  }
  std::vector<__int128> net(n, 0);
  for (size_t e = 0; e < g.arcs.size(); ++e) {
    auto& a = g.arcs[e];
    if (r.flow[e] < a.lower || (a.capacity >= 0 && r.flow[e] > a.capacity)) return "flow outside its bounds";
    net[a.from] += r.flow[e];
    net[a.to] -= r.flow[e];
  }
  for (size_t v = 0; v < n; ++v)
    if (net[v] != g.supply[v]) return "flow is not conserved";
  if (r.status == FlowResult::Status::Unbounded) {
    // Arcs of a cycle of unlimited arcs with negative cost, all in one direction.
    __int128 cost = 0;
    std::vector<int> bal(n, 0);
    for (int e : r.witness) {
      if (e >= static_cast<int>(g.arcs.size())) return "the cycle uses an artificial arc";
      if (g.arcs[e].capacity >= 0) return "the cycle has a capacity";
      cost += g.arcs[e].cost;
      ++bal[g.arcs[e].from];
      --bal[g.arcs[e].to];
    }
    for (int b : bal)
      if (b) return "the cycle is not closed";
    return cost < 0 ? "" : "the cycle does not lower the cost";
  }
  for (size_t e = 0; e < g.arcs.size(); ++e) {
    auto& a = g.arcs[e];
    __int128 rc = static_cast<__int128>(a.cost) + r.potential[a.from] - r.potential[a.to];
    if (rc > 0 && r.flow[e] != a.lower) return "positive reduced cost above the lower bound";
    if (rc < 0 && (a.capacity < 0 || r.flow[e] != a.capacity)) return "negative reduced cost below capacity";
  }
  return {};
}

FlowNetwork readDimacs(std::string_view text) {
  FlowNetwork g;
  std::istringstream in{std::string(text)};
  std::string line;
  int no = 0;
  long arcs = -1;
  while (std::getline(in, line)) {
    ++no;
    std::istringstream ls(line);
    std::string k;
    if (!(ls >> k) || k == "c") continue;
    if (k == "p") {
      std::string kind;
      long n = 0;
      if (!(ls >> kind >> n >> arcs) || kind != "min" || n < 1 || n > 5'000'000 || arcs < 0)
        throw ParseError(no, 1, "expected 'p min NODES ARCS'");
      g.supply.assign(static_cast<size_t>(n), 0);
    } else if (g.supply.empty()) {
      throw ParseError(no, 1, "the problem line 'p min NODES ARCS' must come first");
    } else if (k == "n") {
      long v = 0;
      long long s = 0;
      if (!(ls >> v >> s) || v < 1 || v > static_cast<long>(g.supply.size())) throw ParseError(no, 1, "bad node line");
      if (std::abs(s) > 1'000'000'000'000LL) throw ParseError(no, 1, "supply is larger than 1e12");
      g.supply[static_cast<size_t>(v - 1)] = s;
    } else if (k == "a") {
      long u = 0, v = 0;
      long long lo = 0, cap = 0, cost = 0;
      long n = static_cast<long>(g.supply.size());
      if (!(ls >> u >> v >> lo >> cap >> cost) || u < 1 || u > n || v < 1 || v > n) throw ParseError(no, 1, "bad arc line");
      if (lo > 1'000'000'000'000LL || cap > 1'000'000'000'000LL) throw ParseError(no, 1, "capacity is larger than 1e12");
      if (lo < 0) throw ParseError(no, 1, "lower bounds must not be negative");
      if (std::abs(cost) > 1'000'000'000LL) throw ParseError(no, 1, "arc cost is larger than 1e9");
      g.arcs.push_back({static_cast<int>(u - 1), static_cast<int>(v - 1), lo, cap, cost});
    } else {
      throw ParseError(no, 1, "unknown line type '" + k + "'");
    }
  }
  if (arcs < 0) throw ParseError(no, 1, "no problem line");
  if (arcs != static_cast<long>(g.arcs.size()))
    throw ParseError(no, 1, "the problem line promises " + std::to_string(arcs) + " arcs, found " + std::to_string(g.arcs.size()));
  return g;
}

Problem flowAsProblem(const FlowNetwork& g) {
  Problem p;
  p.name = "flow";
  std::vector<std::vector<Term>> rows(g.supply.size());
  for (size_t e = 0; e < g.arcs.size(); ++e) {
    auto& a = g.arcs[e];
    int j = p.addCol("f" + std::to_string(e + 1), Rational(static_cast<long long>(a.cost)), Rational(static_cast<long long>(a.lower)),
                     a.capacity < 0 ? Bound() : Bound(Rational(static_cast<long long>(a.capacity))), false);
    rows[a.from].push_back({j, Rational(1)});
    rows[a.to].push_back({j, Rational(-1)});
  }
  for (size_t v = 0; v < g.supply.size(); ++v) {
    Rational b(static_cast<long long>(g.supply[v]));
    p.addRow("node" + std::to_string(v + 1), b, b, std::move(rows[v]));
  }
  return p;
}

std::string int128Text(__int128 v) { return BigInt::fromInt128(v).str(); }

}  // namespace fg
