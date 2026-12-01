#include "lp/cholesky.hpp"

#include <algorithm>
#include <cmath>

namespace fg {

// Quotient-graph minimum degree with approximate degrees and element absorption.
std::vector<int> NormalSolver::minimumDegree(const std::vector<std::vector<int>>& adj) {
  int n = static_cast<int>(adj.size());
  std::vector<std::vector<int>> vars(adj), elems(n), elemVars(n);
  std::vector<char> done(n, 0), elemDead(n, 0);
  std::vector<int> degree(n), order, mark(n, -1);
  std::vector<std::vector<int>> bucket(n + 1);
  for (int i = 0; i < n; ++i) {
    degree[i] = static_cast<int>(vars[i].size());
    bucket[degree[i]].push_back(i);
  }
  for (auto& b : bucket) std::reverse(b.begin(), b.end());
  int low = 0;
  while (static_cast<int>(order.size()) < n) {
    while (low <= n && bucket[low].empty()) ++low;
    int p = bucket[low].back();
    bucket[low].pop_back();
    if (done[p] || degree[p] != low) continue;
    done[p] = 1;
    order.push_back(p);
    std::vector<int> le;
    mark[p] = p;
    auto visit = [&](int v) {
      if (!done[v] && mark[v] != p) {
        mark[v] = p;
        le.push_back(v);
      }
    };
    for (int v : vars[p]) visit(v);
    for (int e : elems[p]) {
      if (elemDead[e]) continue;
      for (int v : elemVars[e]) visit(v);
      elemDead[e] = 1;
      elemVars[e].clear();
    }
    for (int v : le) {
      auto& ev = elems[v];
      ev.erase(std::remove_if(ev.begin(), ev.end(), [&](int e) { return elemDead[e] != 0; }), ev.end());
      ev.push_back(p);
      auto& vv = vars[v];
      vv.erase(std::remove_if(vv.begin(), vv.end(), [&](int u) { return done[u] || mark[u] == p; }), vv.end());
      long deg = static_cast<long>(vv.size());
      for (int e : ev) deg += e == p ? static_cast<long>(le.size()) - 1 : static_cast<long>(elemVars[e].size());
      degree[v] = static_cast<int>(std::min<long>(deg, n - static_cast<long>(order.size())));
      bucket[degree[v]].push_back(v);
      low = std::min(low, degree[v]);
    }
    elemVars[p] = std::move(le);
    vars[p].clear();
    elems[p].clear();
  }
  return order;
}

void NormalSolver::analyse(const SparseCols& a) {
  a_ = &a;
  int m = a.m;
  isDense_.assign(a.n, 0);
  dense_.clear();
  double avg = a.n ? static_cast<double>(a.index.size()) / a.n : 0;
  for (int j = 0; j < a.n; ++j) {
    int len = a.start[j + 1] - a.start[j];
    if (m > 100 && len > 40 && len > 15 * avg && dense_.size() < 100) {
      isDense_[j] = 1;
      dense_.push_back(j);
    }
  }
  std::vector<std::vector<int>> rowsOf(m), adj(m);
  for (int j = 0; j < a.n; ++j)
    if (!isDense_[j])
      for (int k = a.start[j]; k < a.start[j + 1]; ++k) rowsOf[a.index[k]].push_back(j);
  std::vector<int> mark(m, -1);
  for (int i = 0; i < m; ++i) {
    mark[i] = i;
    for (int j : rowsOf[i])
      for (int k = a.start[j]; k < a.start[j + 1]; ++k) {
        int r = a.index[k];
        if (mark[r] != i) {
          mark[r] = i;
          adj[i].push_back(r);
        }
      }
  }
  perm_ = minimumDegree(adj);
  inv_.assign(m, 0);
  for (int k = 0; k < m; ++k) inv_[perm_[k]] = k;
  // Elimination tree and row patterns.
  std::vector<std::vector<int>> low(m);
  for (int i = 0; i < m; ++i)
    for (int r : adj[i])
      if (inv_[r] < inv_[i]) low[inv_[i]].push_back(inv_[r]);
  parent_.assign(m, -1);
  std::vector<int> anc(m, -1), count(m, 0);
  std::fill(mark.begin(), mark.end(), -1);
  for (int i = 0; i < m; ++i) {
    for (int k : low[i]) {
      while (anc[k] >= 0 && anc[k] != i) {
        int t = anc[k];
        anc[k] = i;
        k = t;
      }
      if (anc[k] < 0) {
        anc[k] = i;
        parent_[k] = i;
      }
    }
  }
  std::vector<std::vector<int>> rowPat(m);
  for (int i = 0; i < m; ++i) {
    mark[i] = i;
    for (int k : low[i])
      for (int t = k; mark[t] != i; t = parent_[t]) {
        mark[t] = i;
        rowPat[i].push_back(t);
        ++count[t];
      }
  }
  lp_.assign(m + 1, 0);
  for (int k = 0; k < m; ++k) lp_[k + 1] = lp_[k] + count[k];
  li_.resize(static_cast<size_t>(lp_[m]));
  lx_.resize(li_.size());
  diag_.assign(m, 0);
  std::vector<long> pos(lp_.begin(), lp_.end() - 1);
  for (int i = 0; i < m; ++i)
    for (int t : rowPat[i]) li_[static_cast<size_t>(pos[t]++)] = i;
  // Row-wise copy.
  rs_.assign(m + 1, 0);
  ri_.clear();
  rv_.clear();
  std::vector<std::vector<std::pair<int, double>>> rw(m);
  for (int j = 0; j < a.n; ++j)
    if (!isDense_[j])
      for (int k = a.start[j]; k < a.start[j + 1]; ++k) rw[inv_[a.index[k]]].push_back({j, a.value[k]});
  for (int i = 0; i < m; ++i) {
    for (auto [j, v] : rw[i]) {
      ri_.push_back(j);
      rv_.push_back(v);
    }
    rs_[i + 1] = static_cast<int>(ri_.size());
  }
}

// Left-looking column Cholesky.
void NormalSolver::factor(const std::vector<double>& d) {
  int m = a_->m;
  std::vector<double> w(m, 0.0);
  std::vector<int> head(m, -1), next(m, -1);
  std::vector<long> at(lp_.begin(), lp_.end() - 1);
  double biggest = 0;
  for (int k = 0; k < m; ++k) {
    // Column k of the permuted A D A', lower part.
    for (int t = rs_[k]; t < rs_[k + 1]; ++t) {
      int j = ri_[t];
      double f = rv_[t] * d[j];
      for (int q = a_->start[j]; q < a_->start[j + 1]; ++q) {
        int r = inv_[a_->index[q]];
        if (r >= k) w[r] += f * a_->value[q];
      }
    }
    for (int c = head[k]; c >= 0;) {
      int nextC = next[c];
      long p = at[c];
      double f = lx_[static_cast<size_t>(p)];
      for (long q = p; q < lp_[c + 1]; ++q) w[li_[static_cast<size_t>(q)]] -= f * lx_[static_cast<size_t>(q)];
      at[c] = p + 1;
      if (p + 1 < lp_[c + 1]) {
        int r = li_[static_cast<size_t>(p + 1)];
        next[c] = head[r];
        head[r] = c;
      }
      c = nextC;
    }
    double piv = w[k];
    biggest = std::max(biggest, piv);
    w[k] = 0;
    if (piv <= 1e-13 * biggest || !(piv > 1e-280)) piv = 1e128;
    double root = std::sqrt(piv);
    diag_[k] = root;
    for (long q = lp_[k]; q < lp_[k + 1]; ++q) {
      int r = li_[static_cast<size_t>(q)];
      lx_[static_cast<size_t>(q)] = w[r] / root;
      w[r] = 0;
    }
    if (lp_[k] < lp_[k + 1]) {
      int r = li_[static_cast<size_t>(lp_[k])];
      next[k] = head[r];
      head[r] = k;
    }
  }
  // Woodbury: M = S + V V', V the scaled dense columns. W = S^-1 V, schur = I + V' W.
  size_t nd = dense_.size();
  w_.assign(nd, std::vector<double>(m, 0.0));
  schur_.assign(nd * nd, 0.0);
  std::vector<std::vector<double>> v(nd, std::vector<double>(m, 0.0));
  for (size_t c = 0; c < nd; ++c) {
    int j = dense_[c];
    double s = std::sqrt(d[j]);
    for (int q = a_->start[j]; q < a_->start[j + 1]; ++q) v[c][a_->index[q]] = s * a_->value[q];
    w_[c] = v[c];
    solveSparse(w_[c]);
  }
  for (size_t i = 0; i < nd; ++i)
    for (size_t c = 0; c <= i; ++c) {
      double s = i == c ? 1 : 0;
      for (int r = 0; r < m; ++r) s += v[i][r] * w_[c][r];
      schur_[i * nd + c] = s;
    }
  for (size_t k = 0; k < nd; ++k) {
    for (size_t t = 0; t < k; ++t) schur_[k * nd + k] -= schur_[k * nd + t] * schur_[k * nd + t];
    double root = std::sqrt(std::max(schur_[k * nd + k], 1e-300));
    schur_[k * nd + k] = root;
    for (size_t i = k + 1; i < nd; ++i) {
      for (size_t t = 0; t < k; ++t) schur_[i * nd + k] -= schur_[i * nd + t] * schur_[k * nd + t];
      schur_[i * nd + k] /= root;
    }
  }
}

void NormalSolver::solveSparse(std::vector<double>& b) const {
  int m = a_->m;
  std::vector<double> x(m);
  for (int k = 0; k < m; ++k) x[k] = b[perm_[k]];
  for (int k = 0; k < m; ++k) {
    x[k] /= diag_[k];
    double v = x[k];
    if (v != 0)
      for (long q = lp_[k]; q < lp_[k + 1]; ++q) x[li_[static_cast<size_t>(q)]] -= lx_[static_cast<size_t>(q)] * v;
  }
  for (int k = m; k-- > 0;) {
    double v = x[k];
    for (long q = lp_[k]; q < lp_[k + 1]; ++q) v -= lx_[static_cast<size_t>(q)] * x[li_[static_cast<size_t>(q)]];
    x[k] = v / diag_[k];
  }
  for (int k = 0; k < m; ++k) b[perm_[k]] = x[k];
}

void NormalSolver::solve(std::vector<double>& b) const {
  size_t nd = dense_.size();
  if (nd == 0) {
    solveSparse(b);
    return;
  }
  // x = S^-1 b - W schur^-1 W' b
  std::vector<double> t(nd, 0.0);
  for (size_t c = 0; c < nd; ++c)
    for (size_t r = 0; r < b.size(); ++r) t[c] += w_[c][r] * b[r];
  solveSparse(b);
  for (size_t k = 0; k < nd; ++k) {
    for (size_t i = 0; i < k; ++i) t[k] -= schur_[k * nd + i] * t[i];
    t[k] /= schur_[k * nd + k];
  }
  for (size_t k = nd; k-- > 0;) {
    for (size_t i = k + 1; i < nd; ++i) t[k] -= schur_[i * nd + k] * t[i];
    t[k] /= schur_[k * nd + k];
  }
  for (size_t c = 0; c < nd; ++c)
    for (size_t r = 0; r < b.size(); ++r) b[r] -= w_[c][r] * t[c];
}

}  // namespace fg
