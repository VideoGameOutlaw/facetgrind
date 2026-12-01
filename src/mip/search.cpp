// Tree search. Nodes are solved in batches of fixed size; results are merged in batch order, so
// the search does not depend on the number of threads.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <thread>

#include "mip/state.hpp"
#include "mip/symmetry.hpp"

namespace fg {

struct NodeResult {
  enum Kind { Leaf, Branch, Integral, Failed } kind = Leaf;
  TreeNode leaf;
  std::vector<double> x;
  double bound = -kInf;
  int col = -1;
  double split = 0;
  std::shared_ptr<const Basis> basis;
  std::vector<double> y;
  std::vector<BoundChange> fixes;  // valid for both children, not branching decisions
  struct PseudoUpdate {
    int col;
    bool up;
    double gain;
  };
  std::vector<PseudoUpdate> pseudo;
  std::vector<std::vector<double>> points;
  long iterations = 0, strong = 0, orbital = 0, propagations = 0;
  double lastObjGain = -1;
};

struct NodeWorker {
  const Mip& m;
  const Node& node;
  NodeResult r;

  bool bounds(std::vector<double>& lo, std::vector<double>& hi) {
    lo = m.lo_;
    hi = m.hi_;
    std::vector<int> seeds;
    for (auto& b : node.branches) {
      if (b.upper) hi[b.col] = std::min(hi[b.col], b.value);
      else lo[b.col] = std::max(lo[b.col], b.value);
      seeds.push_back(b.col);
    }
    if (!m.generators_.empty()) orbital(lo, hi);
    int badRow = -1;
    bool badHi = false;
    r.leaf.local.clear();
    bool ok = true;
    for (int j = 0; j < m.n_ && ok; ++j) ok = lo[j] <= hi[j];
    if (!ok) {
      r.leaf.infeasible = true;
      r.leaf.byPropagation = true;
      return false;
    }
    if (node.depth > 0) ok = m.propagate(lo, hi, seeds, r.leaf.local, badRow, badHi);
    r.propagations += static_cast<long>(r.leaf.local.size());
    if (!ok) {
      r.leaf.infeasible = true;
      r.leaf.byPropagation = true;
      r.leaf.conflictRow = badRow;
      r.leaf.conflictHi = badHi;
    }
    return ok;
  }

  // Fixes to 0 whole orbits that contain a binary branched to 0, under the symmetries that keep
  // every binary branched to 1 in place.
  void orbital(std::vector<double>& lo, std::vector<double>& hi) {
    std::vector<int> ones, zeros;
    for (auto& b : node.branches) {
      if (b.row != -1) continue;
      if (m.lo_[b.col] != 0 || m.hi_[b.col] != 1) return;  // general integer branching: skip
      (b.upper ? zeros : ones).push_back(b.col);
    }
    if (zeros.empty()) return;
    auto orb = orbits(m.n_, m.generators_, ones);
    std::vector<char> zeroOrbit(m.n_, 0);
    for (int j : zeros) zeroOrbit[orb[j]] = 1;
    for (int j = 0; j < m.n_; ++j)
      if (zeroOrbit[orb[j]] && hi[j] > 0.5 && m.lo_[j] == 0 && m.hi_[j] == 1) {
        if (lo[j] > 0.5) {
          hi[j] = 0;
          return;
        }
        hi[j] = 0;
        ++r.orbital;
      }
  }

  void load(Simplex& sx, const std::vector<double>& lo, const std::vector<double>& hi) {
    sx.load(m.lp_);
    for (int j = 0; j < m.n_; ++j)
      if (lo[j] != m.lp_.lo[j] || hi[j] != m.lp_.hi[j]) sx.setColBounds(j, lo[j], hi[j]);
    if (node.basis) {
      Basis b = *node.basis;
      b.at.resize(static_cast<size_t>(m.n_ + m.lp_.m), At::Basic);
      sx.setBasis(b);
    }
  }

  void run() {
    std::vector<double> lo, hi;
    if (!bounds(lo, hi)) return;
    Simplex sx;
    load(sx, lo, hi);
    SimplexOptions so;
    so.cutoff = m.cutoff();
    Status s = sx.solve(so);
    r.iterations += sx.iterations();
    if (s == Status::Infeasible) {
      LpResult lr = sx.result(s);
      r.leaf.infeasible = true;
      r.leaf.y = m.rowDuals(lr.farkas);
      r.leaf.basis = std::make_shared<Basis>(sx.basis());
      return;
    }
    if (s != Status::Optimal && s != Status::Cutoff) {
      r.kind = NodeResult::Failed;
      return;
    }
    double obj = sx.objective();
    if (s == Status::Cutoff || obj > m.cutoff()) {
      r.bound = std::max(obj, m.cutoff());
      r.leaf.y = m.rowDuals(sx.duals());
      r.leaf.basis = std::make_shared<Basis>(sx.basis());
      return;
    }
    r.bound = obj;
    r.basis = std::make_shared<Basis>(sx.basis());
    r.x.assign(sx.values().begin(), sx.values().begin() + m.n_);
    r.y = sx.duals();
    for (int j = 0; j < m.n_; ++j)
      if (m.isInt_[j] && std::fabs(r.x[j]) > 1e15) {  // beyond what doubles hold exactly
        r.kind = NodeResult::Failed;
        return;
      }
    r.leaf.basis = r.basis;
    if (node.lastCol >= 0 && node.bound > -kInf && node.lastFrac > 1e-9)
      r.pseudo.push_back({node.lastCol, node.lastUp, std::max(0.0, obj - node.bound) / node.lastFrac});
    if (m.integral(r.x)) {
      r.kind = NodeResult::Integral;
      return;
    }
    r.points.push_back(r.x);  // rounding heuristic, at the merge
    if (!m.o_.proof && m.hasInc_) {
      const auto& d = sx.reducedCosts();
      double gap = m.cutoff() - obj;
      for (int j = 0; j < m.n_; ++j) {
        if (!m.isInt_[j] || hi[j] - lo[j] < 0.5 || std::fabs(d[j]) < 1e-7) continue;
        double steps = std::floor(gap / std::fabs(d[j]) + 1e-6);
        if (steps < 0 || steps >= hi[j] - lo[j]) continue;
        if (d[j] > 0 && r.x[j] < lo[j] + 1e-9) r.fixes.push_back({j, true, lo[j] + steps, -2, false});
        if (d[j] < 0 && r.x[j] > hi[j] - 1e-9) r.fixes.push_back({j, false, hi[j] - steps, -2, false});
      }
    }
    r.kind = NodeResult::Branch;
    choose(sx, lo, hi, obj);
  }

  void choose(const Simplex& sx, const std::vector<double>& lo, const std::vector<double>& hi, double obj) {
    struct Cand {
      int j;
      double f, score;
    };
    std::vector<Cand> c;
    double avg[2] = {0, 0};
    int cnt[2] = {0, 0};
    for (int j = 0; j < m.n_; ++j)
      for (int k = 0; k < 2; ++k)
        if (m.pseudo_[j].count[k]) {
          avg[k] += m.pseudo_[j].sum[k] / m.pseudo_[j].count[k];
          ++cnt[k];
        }
    for (int k = 0; k < 2; ++k) avg[k] = cnt[k] ? avg[k] / cnt[k] : 1;
    auto estimate = [&](int j, int k) {
      auto& p = m.pseudo_[j];
      return p.count[k] ? p.sum[k] / p.count[k] : avg[k];
    };
    for (int j = 0; j < m.n_; ++j) {
      if (!m.isInt_[j]) continue;
      double f = r.x[j] - std::floor(r.x[j]);
      if (f < 1e-6 || f > 1 - 1e-6) continue;
      double score = m.o_.branch == MipOptions::Branch::MostFractional
                         ? std::min(f, 1 - f)
                         : std::max(estimate(j, 0) * f, 1e-6) * std::max(estimate(j, 1) * (1 - f), 1e-6);
      c.push_back({j, f, score});
    }
    std::stable_sort(c.begin(), c.end(), [](const Cand& a, const Cand& b) { return a.score > b.score; });
    int pick = c[0].j;
    if (m.o_.branch == MipOptions::Branch::Reliability) {
      double best = -1;
      int tried = 0, sinceBest = 0;
      const int reliable = 4;
      for (auto& e : c) {
        auto& p = m.pseudo_[e.j];
        double score;
        bool needs = std::min(p.count[0], p.count[1]) < reliable && tried < 12 && sinceBest < 6;
        if (needs) {
          ++tried;
          double gain[2];
          bool dead[2];
          for (int k = 0; k < 2; ++k) {
            Simplex t = sx;
            double fl = std::floor(r.x[e.j]);
            if (k == 0) t.setColBounds(e.j, lo[e.j], fl);
            else t.setColBounds(e.j, fl + 1, hi[e.j]);
            SimplexOptions so;
            so.maxIter = t.iterations() + 60;
            so.cutoff = m.cutoff();
            long before = t.iterations();
            Status s = t.dual(so);
            r.iterations += t.iterations() - before;
            ++r.strong;
            dead[k] = s == Status::Infeasible || s == Status::Cutoff;
            gain[k] = dead[k] ? 1e6 : std::max(0.0, t.objective() - obj);
            if (s == Status::IterLimit) gain[k] = std::max(gain[k] * 0.5, 0.0);
            double frac = k == 0 ? e.f : 1 - e.f;
            if (!dead[k] && s == Status::Optimal) r.pseudo.push_back({e.j, k == 1, gain[k] / frac});
            if (s == Status::Optimal && m.integral(t.values())) r.points.push_back(std::vector<double>(t.values().begin(), t.values().begin() + m.n_));
          }
          if (dead[0] || dead[1]) {
            pick = e.j;
            break;
          }
          score = std::max(gain[0], 1e-6) * std::max(gain[1], 1e-6);
        } else {
          score = e.score;
        }
        if (score > best) {
          best = score;
          pick = e.j;
          sinceBest = 0;
        } else {
          ++sinceBest;
        }
      }
    }
    r.col = pick;
    r.split = std::floor(r.x[pick]);
  }
};

void Mip::search() {
  std::vector<Node> open;
  Node first;
  first.tree = 0;
  open.push_back(first);
  tree_[0].col = -2;  // open
  const size_t batch = 8;
  auto leaf = [&](const Node& n, NodeResult& r) {
    TreeNode& t = tree_[n.tree];
    int parent = t.parent;
    t = std::move(r.leaf);
    t.parent = parent;
    t.col = -1;
    if (!o_.proof) {
      t.y.clear();
      t.local.clear();
      t.basis.reset();
    }
  };
  long nextSub = 50;
  while (!open.empty()) {
    if (st_.nodes >= o_.nodeLimit || seconds() > o_.timeLimit) break;
    // Selection: half by best bound, half by depth (until a solution is known, depth only).
    std::vector<Node> work;
    for (size_t k = 0; k < batch && !open.empty(); ++k) {
      bool deep = o_.select == MipOptions::Select::DepthFirst ||
                  (o_.select == MipOptions::Select::Hybrid && (hasInc_ ? k % 2 == 0 : k % 4 != 3));
      size_t best = 0;
      for (size_t i = 1; i < open.size(); ++i) {
        const Node &a = open[i], &b = open[best];
        bool better;
        if (deep) better = a.depth != b.depth ? a.depth > b.depth : a.bound != b.bound ? a.bound < b.bound : a.tree > b.tree;
        else better = a.bound != b.bound ? a.bound < b.bound : a.tree > b.tree;
        if (better) best = i;
      }
      work.push_back(std::move(open[best]));
      open[best] = std::move(open.back());
      open.pop_back();
    }
    std::vector<NodeWorker> workers;
    workers.reserve(work.size());
    for (auto& n : work) workers.push_back({*this, n, {}});
    int threads = std::clamp(o_.threads, 1, 4);
    if (threads == 1 || work.size() == 1) {
      for (auto& w : workers) w.run();
    } else {
      std::atomic<size_t> nextJob{0};
      std::vector<std::thread> pool;
      for (int t = 0; t < threads; ++t)
        pool.emplace_back([&] {
          for (size_t i; (i = nextJob++) < workers.size();) workers[i].run();
        });
      for (auto& t : pool) t.join();
    }
    for (size_t k = 0; k < work.size(); ++k) {
      Node& n = work[k];
      NodeResult& r = workers[k].r;
      ++st_.nodes;
      st_.lpIterations += r.iterations;
      st_.strongBranches += r.strong;
      st_.orbitalFixings += r.orbital;
      st_.propagations += r.propagations;
      for (auto& u : r.pseudo) {
        pseudo_[u.col].sum[u.up] += u.gain;
        ++pseudo_[u.col].count[u.up];
      }
      if (o_.heuristics || !hasInc_)
        for (auto& pt : r.points) tryPoint(pt, "rounding");
      if (r.kind == NodeResult::Failed) {  // numerical trouble: leave the node open
        openBound_ = std::min(openBound_, n.bound);
        continue;
      }
      if (r.kind == NodeResult::Leaf) {
        if (o_.conflicts && r.leaf.infeasible && !r.leaf.y.empty()) addConflict(r.leaf.y);
        leaf(n, r);
        continue;
      }
      if (r.kind == NodeResult::Integral) {
        auto rows = askLazy(r.x, true);
        if (addLazy(rows)) {
          n.basis = r.basis;
          open.push_back(std::move(n));
          continue;
        }
        tryPoint(r.x, "tree");
        bool pruned = hasInc_ && r.bound > cutoff();
        // The relaxation's value belongs to a feasible point: nothing better lies below.
        if (pruned) {
          r.leaf.y = rowDuals(r.y);
          leaf(n, r);
          continue;
        }
        // The point failed the exact test: split on an unfixed integer variable.
        auto lo = lo_, hi = hi_;
        for (auto& b : n.branches) (b.upper ? hi : lo)[b.col] = b.upper ? std::min(hi[b.col], b.value) : std::max(lo[b.col], b.value);
        int pick = -1;
        for (int j = 0; j < n_ && pick < 0; ++j)
          if (isInt_[j] && hi[j] - lo[j] > 0.5) pick = j;
        if (pick < 0) {
          r.leaf.y = rowDuals(r.y);
          leaf(n, r);
          continue;
        }
        r.col = pick;
        double v = std::round(r.x[pick]);
        r.split = v >= hi[pick] - 0.5 ? v - 1 : v;
      }
      if (r.bound > cutoff()) {
        r.leaf.y = rowDuals(r.y);
        leaf(n, r);
        continue;
      }
      auto lazies = askLazy(r.x, false);
      if (addLazy(lazies)) {
        n.basis = r.basis;
        open.push_back(std::move(n));
        continue;
      }
      double f = r.x[r.col] - r.split;
      int down = static_cast<int>(tree_.size());
      tree_[n.tree].col = r.col;
      tree_[n.tree].split = r.split;
      tree_[n.tree].down = down;
      tree_[n.tree].up = down + 1;
      for (int side = 0; side < 2; ++side) {
        TreeNode t;
        t.parent = n.tree;
        t.col = -2;
        tree_.push_back(std::move(t));
        Node c;
        c.tree = down + side;
        c.depth = n.depth + 1;
        c.bound = r.bound;
        c.branches = n.branches;
        c.branches.insert(c.branches.end(), r.fixes.begin(), r.fixes.end());
        c.branches.push_back({r.col, side == 0, side == 0 ? r.split : r.split + 1, -1, false});
        c.basis = r.basis;
        c.lastCol = r.col;
        c.lastUp = side == 1;
        c.lastFrac = side == 0 ? f : 1 - f;
        open.push_back(std::move(c));
      }
    }
    if (o_.heuristics && o_.depth == 0 && st_.nodes >= nextSub && !open.empty()) {
      nextSub = st_.nodes * 3;
      const Node* best = &open[0];
      for (auto& n : open)
        if (n.bound < best->bound) best = &n;
      for (auto& w : workers)
        if (!w.r.x.empty()) {
          subMip(w.r.x, false);
          if (hasInc_) subMip(w.r.x, true);
          break;
        }
    }
  }
  for (auto& n : open) openBound_ = std::min(openBound_, n.bound);
}

}  // namespace fg
