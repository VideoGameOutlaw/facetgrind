// Formulation symmetry: automorphisms of the variable/row graph by colour refinement with
// individualisation, and orbits under the generators that fix a given set of variables.
#include <algorithm>
#include <map>
#include <numeric>

#include "mip/state.hpp"
#include "mip/symmetry.hpp"

namespace fg {

namespace {

struct Graph {
  int n = 0, m = 0;
  std::vector<std::vector<std::pair<int, int>>> adj;  // vertex -> (vertex, coefficient class)
};

// Refines a colouring of variables (0..n-1) and rows (n..n+m-1) to the coarsest stable one.
void refine(const Graph& g, std::vector<int>& color) {
  size_t N = g.adj.size();
  size_t classes = 0;
  for (;;) {
    std::map<std::pair<int, std::vector<std::pair<int, int>>>, int> ids;
    std::vector<std::pair<int, std::vector<std::pair<int, int>>>> sig(N);
    for (size_t v = 0; v < N; ++v) {
      sig[v].first = color[v];
      for (auto [w, c] : g.adj[v]) sig[v].second.push_back({color[w], c});
      std::sort(sig[v].second.begin(), sig[v].second.end());
      ids.emplace(sig[v], 0);
    }
    int k = 0;
    for (auto& [s, id] : ids) id = k++;
    for (size_t v = 0; v < N; ++v) color[v] = ids[sig[v]];
    if (ids.size() == classes) return;
    classes = ids.size();
  }
}

// Follows the same individualisations on both sides until both colourings are discrete.
bool matchUp(const Graph& g, std::vector<int> a, std::vector<int> b, std::vector<int>& perm, int& budget) {
  size_t N = g.adj.size();
  for (;;) {
    if (--budget < 0) return false;
    refine(g, a);
    refine(g, b);
    std::map<int, std::vector<int>> ca, cb;
    for (size_t v = 0; v < N; ++v) {
      ca[a[v]].push_back(static_cast<int>(v));
      cb[b[v]].push_back(static_cast<int>(v));
    }
    if (ca.size() != cb.size()) return false;
    int split = -1;
    for (auto ita = ca.begin(), itb = cb.begin(); ita != ca.end(); ++ita, ++itb) {
      if (ita->first != itb->first || ita->second.size() != itb->second.size()) return false;
      if (split < 0 && ita->second.size() > 1) split = ita->first;
    }
    if (split < 0) {
      perm.assign(N, 0);
      for (auto& [c, vs] : ca) perm[vs[0]] = cb[c][0];
      return true;
    }
    int fresh = static_cast<int>(N) + 1;
    // Prefer mapping a vertex to itself, which keeps generators small.
    int u = ca[split][0];
    auto& candidates = cb[split];
    int w = std::find(candidates.begin(), candidates.end(), u) != candidates.end() ? u : candidates[0];
    a[u] = fresh;
    b[w] = fresh;
  }
}

}  // namespace

std::vector<std::vector<int>> findAutomorphisms(const Problem& p) {
  Graph g;
  g.n = static_cast<int>(p.cols.size());
  g.m = static_cast<int>(p.rows.size());
  if (g.n == 0 || g.n + g.m > 600 || p.nonzeros() > 6000) return {};
  g.adj.resize(static_cast<size_t>(g.n + g.m));
  std::map<Rational, int> coef;
  std::map<std::string, int> kind;
  std::vector<int> color;
  auto key = [](const Bound& b) { return b ? b->str() : std::string("inf"); };
  for (auto& c : p.cols) {
    std::string k = "v" + c.cost.str() + "|" + key(c.lo) + "|" + key(c.hi) + (c.integer ? "i" : "c");
    color.push_back(kind.try_emplace(k, static_cast<int>(kind.size())).first->second);
  }
  for (int i = 0; i < g.m; ++i) {
    auto& r = p.rows[i];
    std::string k = "r" + key(r.lo) + "|" + key(r.hi);
    color.push_back(kind.try_emplace(k, static_cast<int>(kind.size())).first->second);
    for (auto& t : r.terms) {
      int c = coef.try_emplace(t.v, static_cast<int>(coef.size())).first->second;
      g.adj[t.col].push_back({g.n + i, c});
      g.adj[g.n + i].push_back({t.col, c});
    }
  }
  std::vector<int> base = color;
  refine(g, base);
  std::map<int, std::vector<int>> cells;
  for (int v = 0; v < g.n; ++v) cells[base[v]].push_back(v);
  std::vector<std::vector<int>> gens;
  std::vector<int> root(g.n);
  std::iota(root.begin(), root.end(), 0);
  auto find = [&](int v) {
    while (root[v] != v) v = root[v] = root[root[v]];
    return v;
  };
  int budget = 400;
  for (auto& [c, vs] : cells) {
    for (size_t i = 1; i < vs.size() && budget > 0; ++i) {
      // Neighbours in the cell first; skip pairs already known to be equivalent.
      if (find(vs[i - 1]) == find(vs[i])) continue;
      auto a = base, b = base;
      int fresh = g.n + g.m + 1;
      a[vs[i - 1]] = fresh;
      b[vs[i]] = fresh;
      std::vector<int> perm;
      if (!matchUp(g, a, b, perm, budget)) continue;
      if (!isAutomorphism(p, std::vector<int>(perm.begin(), perm.begin() + g.n))) continue;
      perm.resize(static_cast<size_t>(g.n));
      for (int v = 0; v < g.n; ++v) root[find(v)] = find(perm[v]);
      gens.push_back(std::move(perm));
    }
  }
  return gens;
}

bool isAutomorphism(const Problem& p, const std::vector<int>& perm) {
  size_t n = p.cols.size();
  std::vector<char> hit(n, 0);
  for (size_t j = 0; j < n; ++j) {
    if (perm[j] < 0 || perm[j] >= static_cast<int>(n) || hit[perm[j]]) return false;
    hit[perm[j]] = 1;
    auto &a = p.cols[j], &b = p.cols[perm[j]];
    if (a.cost != b.cost || a.lo != b.lo || a.hi != b.hi || a.integer != b.integer) return false;
  }
  auto text = [](const Bound& lo, const Bound& hi, std::vector<Term> t) {
    std::sort(t.begin(), t.end(), [](const Term& a, const Term& b) { return a.col < b.col; });
    std::string s = (lo ? lo->str() : "-") + std::string("|") + (hi ? hi->str() : "-");
    for (auto& e : t) s += " " + std::to_string(e.col) + ":" + e.v.str();
    return s;
  };
  std::map<std::string, int> count;
  for (auto& r : p.rows) {
    ++count[text(r.lo, r.hi, r.terms)];
    auto t = r.terms;
    for (auto& e : t) e.col = perm[e.col];
    --count[text(r.lo, r.hi, t)];
  }
  return std::all_of(count.begin(), count.end(), [](auto& e) { return e.second == 0; });
}

std::vector<int> orbits(int n, const std::vector<std::vector<int>>& gens, const std::vector<int>& fixed) {
  std::vector<int> root(n);
  std::iota(root.begin(), root.end(), 0);
  auto find = [&](int v) {
    while (root[v] != v) v = root[v] = root[root[v]];
    return v;
  };
  for (auto& g : gens) {
    if (std::any_of(fixed.begin(), fixed.end(), [&](int v) { return g[v] != v; })) continue;
    for (int v = 0; v < n; ++v) {
      int a = find(v), b = find(g[v]);
      if (a != b) root[std::max(a, b)] = std::min(a, b);
    }
  }
  for (int v = 0; v < n; ++v) root[v] = find(v);
  return root;
}

void Mip::findSymmetry() {
  generators_ = findAutomorphisms(p_);
  st_.generators = static_cast<int>(generators_.size());
}

}  // namespace fg
