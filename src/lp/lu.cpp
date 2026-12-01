#include "lp/lu.hpp"

#include <algorithm>
#include <cmath>

namespace fg {

namespace {
constexpr double kDrop = 1e-14;
constexpr double kThreshold = 0.1;
constexpr double kAbsPivot = 1e-10;

// Doubly linked lists of items bucketed by count.
struct Buckets {
  std::vector<int> head, next, prev, count;
  Buckets(int items, int maxCount) : head(maxCount + 2, -1), next(items, -1), prev(items, -1), count(items, -1) {}
  void insert(int x, int c) {
    count[x] = c;
    prev[x] = -1;
    next[x] = head[c];
    if (head[c] >= 0) prev[head[c]] = x;
    head[c] = x;
  }
  void remove(int x) {
    if (count[x] < 0) return;
    if (prev[x] >= 0) next[prev[x]] = next[x];
    else head[count[x]] = next[x];
    if (next[x] >= 0) prev[next[x]] = prev[x];
    count[x] = -1;
  }
  void move(int x, int c) {
    if (count[x] == c) return;
    remove(x);
    insert(x, c);
  }
};
}  // namespace

std::vector<int> Lu::factor(const LpData& d, std::vector<int>& basis) {
  m_ = d.m;
  lcol_.assign(m_, {});
  lrow_.assign(m_, {});
  ucol_.assign(m_, {});
  urow_.assign(m_, {});
  diag_.assign(m_, 0);
  lseq_.clear();
  ltseq_.clear();
  seq_.clear();
  where_.assign(m_, -1);
  reta_.clear();
  mark_.assign(m_, 0);
  stamp_ = 0;
  growth_ = 0;

  Lists act(m_), ucols(m_);
  std::vector<std::vector<int>> rows(m_);
  for (int k = 0; k < m_; ++k) {
    int j = basis[k];
    if (j >= d.n) {
      act[k].push_back({j - d.n, -1.0});
    } else {
      for (int t = d.start[j]; t < d.start[j + 1]; ++t)
        if (std::fabs(d.value[t]) > kDrop) act[k].push_back({d.index[t], d.value[t]});
    }
    for (auto& e : act[k]) rows[e.i].push_back(k);
  }
  Buckets cb(m_, m_), rb(m_, m_);
  for (int k = m_; k-- > 0;) {
    cb.insert(k, static_cast<int>(act[k].size()));
    rb.insert(k, static_cast<int>(rows[k].size()));
  }
  std::vector<int> slotOf(m_, -1);
  std::vector<double> work(m_, 0);
  std::vector<int> seen(m_, -1);
  int tick = 0;

  auto colMax = [&](int k) {
    double mx = 0;
    for (auto& e : act[k]) mx = std::max(mx, std::fabs(e.v));
    return mx;
  };
  auto dropFromRow = [&](int i, int k) {
    auto& r = rows[i];
    auto it = std::find(r.begin(), r.end(), k);
    *it = r.back();
    r.pop_back();
  };

  for (int step = 0; step < m_; ++step) {
    int bestRow = -1, bestCol = -1;
    double bestMerit = 1e300, bestAbs = 0;
    int looked = 0;
    auto consider = [&](int i, int k, double v, double merit) {
      if (merit < bestMerit || (merit == bestMerit && std::fabs(v) > bestAbs)) {
        bestMerit = merit;
        bestAbs = std::fabs(v);
        bestRow = i;
        bestCol = k;
      }
    };
    auto enough = [&] { return looked >= 4 && bestRow >= 0; };
    for (int c = 1; c <= m_ - step && !enough(); ++c) {
      if (bestRow >= 0 && bestMerit <= static_cast<double>(c - 1) * (c - 1)) break;
      for (int k = cb.head[c]; k >= 0 && !enough();) {
        int nextK = cb.next[k];
        double mx = colMax(k);
        if (mx < kAbsPivot) {
          // Numerically empty column: take it out of consideration.
          for (auto& e : act[k]) {
            dropFromRow(e.i, k);
            rb.move(e.i, static_cast<int>(rows[e.i].size()));
          }
          act[k].clear();
          cb.remove(k);
        } else {
          for (auto& e : act[k])
            if (std::fabs(e.v) >= kThreshold * mx)
              consider(e.i, k, e.v, static_cast<double>(rows[e.i].size() - 1) * (c - 1));
          ++looked;
        }
        k = nextK;
      }
      if (bestRow >= 0 && bestMerit <= static_cast<double>(c) * (c - 1)) break;
      for (int i = rb.head[c]; i >= 0 && !enough(); i = rb.next[i]) {
        for (int k : rows[i]) {
          double mx = 0, v = 0;
          for (auto& e : act[k]) {
            mx = std::max(mx, std::fabs(e.v));
            if (e.i == i) v = e.v;
          }
          if (std::fabs(v) >= kThreshold * mx && std::fabs(v) >= kAbsPivot)
            consider(i, k, v, static_cast<double>(act[k].size() - 1) * (c - 1));
        }
        ++looked;
      }
    }
    if (bestRow < 0) break;
    int p = bestRow, q = bestCol;
    double piv = 0;
    auto& l = lcol_[p];
    for (auto& e : act[q]) {
      if (e.i == p) piv = e.v;
      else l.push_back({e.i, e.v});
    }
    for (auto& e : l) e.v /= piv;
    // Remove column q and row p from the active matrix.
    for (auto& e : act[q]) {
      if (e.i == p) continue;
      dropFromRow(e.i, q);
    }
    act[q].clear();
    cb.remove(q);
    rb.remove(p);
    for (auto& e : l) work[e.i] = e.v;
    for (int k : rows[p]) {
      if (k == q) continue;
      auto& col = act[k];
      double f = 0;
      for (size_t t = 0; t < col.size(); ++t)
        if (col[t].i == p) {
          f = col[t].v;
          col[t] = col.back();
          col.pop_back();
          break;
        }
      ucols[k].push_back({p, f});
      if (!l.empty()) {
        ++tick;
        for (size_t t = 0; t < col.size();) {
          int i = col[t].i;
          if (work[i] != 0) {
            seen[i] = tick;
            col[t].v -= f * work[i];
            if (std::fabs(col[t].v) < kDrop) {
              dropFromRow(i, k);
              col[t] = col.back();
              col.pop_back();
              continue;
            }
          }
          ++t;
        }
        for (auto& e : l)
          if (seen[e.i] != tick) {
            double v = -f * e.v;
            if (std::fabs(v) < kDrop) continue;
            col.push_back({e.i, v});
            rows[e.i].push_back(k);
          }
      }
      cb.move(k, static_cast<int>(col.size()));
    }
    for (auto& e : l) {
      work[e.i] = 0;
      rb.move(e.i, static_cast<int>(rows[e.i].size()));
    }
    rows[p].clear();
    slotOf[q] = p;
    diag_[p] = piv;
    where_[p] = static_cast<int>(seq_.size());
    seq_.push_back(p);
    ltseq_.push_back(p);
    if (!l.empty()) lseq_.push_back(p);
  }

  // Repair: give every unpivoted row its own logical.
  std::vector<int> displaced;
  std::vector<int> newBasis(m_, -1);
  for (int k = 0; k < m_; ++k) {
    if (slotOf[k] >= 0) {
      newBasis[slotOf[k]] = basis[k];
      ucol_[slotOf[k]] = std::move(ucols[k]);
    } else {
      displaced.push_back(basis[k]);
    }
  }
  if (!displaced.empty()) {
    basis = newBasis;
    for (int r = 0; r < m_; ++r)
      if (basis[r] < 0) basis[r] = d.n + r;
    auto again = factor(d, basis);  // the repaired matrix is nonsingular up to rounding
    displaced.insert(displaced.end(), again.begin(), again.end());
    return displaced;
  }
  basis = std::move(newBasis);
  base_ = 0;
  for (int k = 0; k < m_; ++k) {
    for (auto& e : ucol_[k]) urow_[e.i].push_back({k, e.v});
    base_ += ucol_[k].size() + lcol_[k].size();
    for (auto& e : lcol_[k]) lrow_[e.i].push_back({k, e.v});
  }
  return displaced;
}

bool Lu::reach(const SVec& x, const Lists& adj, std::vector<int>& topo) {
  topo.clear();
  if (!x.sparse || x.idx.size() * 10 > static_cast<size_t>(m_)) return false;
  if (++stamp_ == 0x7fffffff) {
    std::fill(mark_.begin(), mark_.end(), 0);
    stamp_ = 1;
  }
  size_t limit = static_cast<size_t>(m_) / 5 + 1;
  for (int s : x.idx) {
    if (mark_[s] == stamp_ || x.a[s] == 0) continue;
    mark_[s] = stamp_;
    stackNode_.assign(1, s);
    stackPos_.assign(1, 0);
    while (!stackNode_.empty()) {
      int u = stackNode_.back();
      size_t& k = stackPos_.back();
      if (k < adj[u].size()) {
        int w = adj[u][k++].i;
        if (mark_[w] != stamp_) {
          mark_[w] = stamp_;
          stackNode_.push_back(w);
          stackPos_.push_back(0);
        }
      } else {
        topo.push_back(u);
        if (topo.size() > limit) return false;
        stackNode_.pop_back();
        stackPos_.pop_back();
      }
    }
  }
  std::reverse(topo.begin(), topo.end());
  return true;
}

void Lu::solveL(SVec& x) {
  auto step = [&](int p) {
    double v = x.a[p];
    if (v == 0) return;
    if (std::fabs(v) < kDrop) {
      x.a[p] = 0;
      return;
    }
    for (auto& e : lcol_[p]) x.a[e.i] -= e.v * v;
  };
  if (reach(x, lcol_, topo_)) {
    for (int p : topo_) step(p);
    x.idx = topo_;
  } else {
    for (int p : lseq_) step(p);
    x.sparse = false;
  }
}

void Lu::solveLt(SVec& x) {
  auto step = [&](int i) {
    double v = x.a[i];
    if (v == 0) return;
    if (std::fabs(v) < kDrop) {
      x.a[i] = 0;
      return;
    }
    for (auto& e : lrow_[i]) x.a[e.i] -= e.v * v;
  };
  if (reach(x, lrow_, topo_)) {
    for (int p : topo_) step(p);
    x.idx = topo_;
  } else {
    for (size_t k = ltseq_.size(); k-- > 0;) step(ltseq_[k]);
    x.sparse = false;
  }
}

void Lu::solveU(SVec& x) {
  auto step = [&](int p) {
    double v = x.a[p];
    if (v == 0) return;
    if (std::fabs(v) < kDrop) {
      x.a[p] = 0;
      return;
    }
    v /= diag_[p];
    x.a[p] = v;
    for (auto& e : ucol_[p]) x.a[e.i] -= e.v * v;
  };
  if (reach(x, ucol_, topo_)) {
    for (int p : topo_) step(p);
    x.idx = topo_;
  } else {
    for (size_t k = seq_.size(); k-- > 0;)
      if (seq_[k] >= 0) step(seq_[k]);
    x.sparse = false;
  }
}

void Lu::solveUt(SVec& x) {
  auto step = [&](int p) {
    double v = x.a[p];
    if (v == 0) return;
    if (std::fabs(v) < kDrop) {
      x.a[p] = 0;
      return;
    }
    v /= diag_[p];
    x.a[p] = v;
    for (auto& e : urow_[p]) x.a[e.i] -= e.v * v;
  };
  if (reach(x, urow_, topo_)) {
    for (int p : topo_) step(p);
    x.idx = topo_;
  } else {
    for (int p : seq_)
      if (p >= 0) step(p);
    x.sparse = false;
  }
}

void Lu::ftran(SVec& x, bool keepSpike) {
  solveL(x);
  for (auto& r : reta_) {
    double s = 0;
    for (auto& e : r.e) s += e.v * x.a[e.i];
    if (s != 0) {
      if (x.sparse && x.a[r.p] == 0 && std::find(x.idx.begin(), x.idx.end(), r.p) == x.idx.end()) x.idx.push_back(r.p);
      x.a[r.p] += s;
    }
  }
  if (keepSpike) {
    spike_.clear();
    x.forEach([&](int i, double v) { spike_.push_back({i, v}); });
  }
  solveU(x);
}

void Lu::btran(SVec& y) {
  solveUt(y);
  for (size_t k = reta_.size(); k-- > 0;) {
    auto& r = reta_[k];
    double v = y.a[r.p];
    if (v == 0) continue;
    for (auto& e : r.e) {
      if (y.sparse && y.a[e.i] == 0) y.idx.push_back(e.i);
      y.a[e.i] += e.v * v;
    }
  }
  if (y.sparse && !reta_.empty()) {  // the list may now hold repeats
    ++stamp_;
    size_t w = 0;
    for (int i : y.idx)
      if (mark_[i] != stamp_) {
        mark_[i] = stamp_;
        y.idx[w++] = i;
      }
    y.idx.resize(w);
  }
  solveLt(y);
}

bool Lu::update(int p, double pivot) {
  // Row p of U is eliminated with the rows below it. The multipliers solve a triangular system
  // with U transposed and right-hand side e_p.
  RowEta eta;
  eta.p = p;
  double dp = diag_[p];
  if (!urow_[p].empty()) {
    static thread_local SVec y;
    if (static_cast<int>(y.a.size()) != m_) y.resize(m_);
    else y.clear();
    y.a[p] = 1;
    y.idx.push_back(p);
    solveUt(y);
    double yp = y.a[p];
    y.forEach([&](int i, double v) {
      if (i != p) eta.e.push_back({i, v / yp});
    });
  }
  double nd = 0;
  std::vector<Entry> spike;
  {
    static thread_local std::vector<double> dense;
    if (static_cast<int>(dense.size()) < m_) dense.assign(m_, 0);
    for (auto& e : spike_) dense[e.i] = e.v;
    nd = dense[p];
    for (auto& e : eta.e) nd += e.v * dense[e.i];
    for (auto& e : spike_) dense[e.i] = 0;
  }
  double expect = pivot * dp;
  if (std::fabs(nd) < 1e-11 || std::fabs(nd - expect) > 1e-6 * std::max(1.0, std::fabs(nd))) return false;
  auto dropEntry = [](std::vector<Entry>& v, int i) {
    for (size_t k = 0; k < v.size(); ++k)
      if (v[k].i == i) {
        v[k] = v.back();
        v.pop_back();
        return;
      }
  };
  for (auto& e : ucol_[p]) dropEntry(urow_[e.i], p);
  for (auto& e : urow_[p]) dropEntry(ucol_[e.i], p);
  urow_[p].clear();
  ucol_[p].clear();
  for (auto& e : spike_)
    if (e.i != p && std::fabs(e.v) > kDrop) {
      ucol_[p].push_back(e);
      urow_[e.i].push_back({p, e.v});
    }
  diag_[p] = nd;
  seq_[where_[p]] = -1;
  where_[p] = static_cast<int>(seq_.size());
  seq_.push_back(p);
  growth_ += static_cast<double>(ucol_[p].size() + eta.e.size());
  reta_.push_back(std::move(eta));
  return true;
}

}  // namespace fg
