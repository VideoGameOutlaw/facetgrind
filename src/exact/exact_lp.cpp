#include "exact/exact_lp.hpp"

#include <algorithm>
#include <map>

namespace fg {

ExactLp ExactLp::from(const Problem& p) {
  ExactLp e;
  for (auto& c : p.cols) {
    e.cost.push_back(p.maximize ? -c.cost : c.cost);
    e.lo.push_back(c.lo);
    e.hi.push_back(c.hi);
  }
  e.rows = p.rows;
  e.offset = p.maximize ? -p.offset : p.offset;
  return e;
}

bool ExactKernel::factor(std::vector<SparseRow> in, int size) {
  k_ = size;
  steps_.clear();
  std::vector<std::map<int, Rational>> rows(size);
  std::vector<std::map<int, char>> cols(size);
  for (int i = 0; i < size; ++i)
    for (auto& [j, v] : in[i]) {
      cols[j][i] = 1;
      rows[i].emplace(j, std::move(v));
    }
  std::vector<char> rowDone(size, 0), colDone(size, 0);
  std::vector<int> queue;  // rows and columns (offset by size) that became singletons
  for (int i = 0; i < size; ++i) {
    if (rows[i].size() == 1) queue.push_back(i);
    if (cols[i].size() == 1) queue.push_back(size + i);
  }
  for (int step = 0; step < size; ++step) {
    int p = -1, q = -1;
    while (!queue.empty() && p < 0) {
      int t = queue.back();
      queue.pop_back();
      if (t < size) {
        if (!rowDone[t] && rows[t].size() == 1) {
          p = t;
          q = rows[t].begin()->first;
        }
      } else if (!colDone[t - size] && cols[t - size].size() == 1) {
        q = t - size;
        p = cols[q].begin()->first;
      }
    }
    if (p < 0) {
      size_t best = static_cast<size_t>(-1);
      for (int i = 0; i < size; ++i) {
        if (rowDone[i]) continue;
        if (rows[i].empty()) return false;
        if (rows[i].size() - 1 >= best) continue;
        for (auto& [j, v] : rows[i]) {
          size_t merit = (rows[i].size() - 1) * (cols[j].size() - 1);
          if (merit < best) {
            best = merit;
            p = i;
            q = j;
          }
        }
      }
      if (p < 0) return false;
    }
    Step s;
    s.row = p;
    s.col = q;
    s.pivot = rows[p].at(q);
    for (auto& [j, v] : rows[p])
      if (j != q) s.upper.push_back({j, v});
    Rational inv = s.pivot.inverse();
    std::vector<int> users;
    for (auto& [i, u] : cols[q])
      if (i != p) users.push_back(i);
    for (int i : users) {
      Rational f = rows[i].at(q) * inv;
      rows[i].erase(q);
      for (auto& [j, v] : s.upper) {
        Rational t = f * v;
        auto it = rows[i].find(j);
        if (it == rows[i].end()) {
          rows[i].emplace(j, -t);
          cols[j][i] = 1;
        } else {
          it->second -= t;
          if (it->second.isZero()) {
            rows[i].erase(it);
            cols[j].erase(i);
            if (cols[j].size() == 1) queue.push_back(size + j);
          }
        }
      }
      if (rows[i].size() == 1) queue.push_back(i);
      s.lower.push_back({i, std::move(f)});
    }
    for (auto& [j, v] : s.upper) {
      cols[j].erase(p);
      if (cols[j].size() == 1) queue.push_back(size + j);
      if (cols[j].empty()) return false;
    }
    cols[q].clear();
    rows[p].clear();
    rowDone[p] = colDone[q] = 1;
    steps_.push_back(std::move(s));
  }
  return true;
}

std::vector<Rational> ExactKernel::solve(std::vector<Rational> b) const {
  for (auto& s : steps_)
    if (!b[s.row].isZero())
      for (auto& [i, f] : s.lower) b[i] -= f * b[s.row];
  std::vector<Rational> x(k_);
  for (size_t t = steps_.size(); t-- > 0;) {
    auto& s = steps_[t];
    Rational v = b[s.row];
    for (auto& [j, u] : s.upper)
      if (!x[j].isZero()) v -= u * x[j];
    x[s.col] = v / s.pivot;
  }
  return x;
}

std::vector<Rational> ExactKernel::solveT(std::vector<Rational> c) const {
  std::vector<Rational> y(k_);
  for (auto& s : steps_) {
    Rational v = c[s.col] / s.pivot;
    if (!v.isZero())
      for (auto& [j, u] : s.upper) c[j] -= u * v;
    y[s.row] = std::move(v);
  }
  for (size_t t = steps_.size(); t-- > 0;) {
    auto& s = steps_[t];
    for (auto& [i, f] : s.lower)
      if (!y[i].isZero()) y[s.row] -= f * y[i];
  }
  return y;
}

namespace {

class Pivoter {
 public:
  Pivoter(const ExactLp& lp, const Basis& start) : lp_(lp), n_(lp.n()), m_(lp.m()), at_(start.at) {
    colRows_.resize(n_);
    for (int i = 0; i < m_; ++i)
      for (auto& t : lp.rows[i].terms) colRows_[t.col].push_back({i, &t.v});
    if (static_cast<int>(at_.size()) != n_ + m_) reset();
    for (int j = 0; j < n_ + m_; ++j) settle(j);
    if (!refactor()) {
      reset();
      refactor();
    }
  }

  ExactResult run(int maxPivots) {
    ExactResult r;
    for (;;) {
      values();
      bool phase1 = false;
      std::vector<Rational> cost(n_ + m_);
      for (int j = 0; j < n_ + m_; ++j) {
        if (at_[j] != At::Basic) continue;
        if (lo(j) && x_[j] < *lo(j)) {
          cost[j] = Rational(-1);
          phase1 = true;
        } else if (hi(j) && x_[j] > *hi(j)) {
          cost[j] = Rational(1);
          phase1 = true;
        }
      }
      if (!phase1)
        for (int j = 0; j < n_; ++j) cost[j] = lp_.cost[j];
      prices(cost, phase1);
      int q = -1;
      for (int j = 0; j < n_ + m_; ++j) {
        if (at_[j] == At::Basic || (lo(j) && hi(j) && *lo(j) == *hi(j))) continue;
        int s = d_[j].sign();
        if ((at_[j] != At::Upper && s < 0) || (at_[j] != At::Lower && s > 0)) {
          q = j;
          break;  // smallest index
        }
      }
      if (q < 0) {
        r.status = phase1 ? Status::Infeasible : Status::Optimal;
        r.startWasOptimal = r.pivots == 0;
        fill(r, phase1);
        return r;
      }
      if (r.pivots >= maxPivots) {
        r.status = Status::IterLimit;
        fill(r, phase1);
        return r;
      }
      if (!pivot(q, phase1, r)) return r;
      ++r.pivots;
    }
  }

 private:
  const Bound& lo(int j) const { return j < n_ ? lp_.lo[j] : lp_.rows[j - n_].lo; }
  const Bound& hi(int j) const { return j < n_ ? lp_.hi[j] : lp_.rows[j - n_].hi; }

  void reset() {
    at_.assign(n_ + m_, At::Lower);
    for (int i = 0; i < m_; ++i) at_[n_ + i] = At::Basic;
    for (int j = 0; j < n_ + m_; ++j) settle(j);
  }
  void settle(int j) {
    if (at_[j] == At::Basic) return;
    if (at_[j] == At::Free && (lo(j) || hi(j))) at_[j] = At::Lower;
    if (at_[j] == At::Lower && !lo(j)) at_[j] = hi(j) ? At::Upper : At::Free;
    if (at_[j] == At::Upper && !hi(j)) at_[j] = lo(j) ? At::Lower : At::Free;
  }
  Rational resting(int j) const {
    return at_[j] == At::Lower ? *lo(j) : at_[j] == At::Upper ? *hi(j) : Rational();
  }

  bool refactor() {
    kcols_.clear();
    krows_.clear();
    std::vector<int> colPos(n_, -1);
    for (int j = 0; j < n_; ++j)
      if (at_[j] == At::Basic) {
        colPos[j] = static_cast<int>(kcols_.size());
        kcols_.push_back(j);
      }
    rowPos_.assign(m_, -1);
    for (int i = 0; i < m_; ++i)
      if (at_[n_ + i] != At::Basic) {
        rowPos_[i] = static_cast<int>(krows_.size());
        krows_.push_back(i);
      }
    if (kcols_.size() != krows_.size()) return false;
    std::vector<ExactKernel::SparseRow> rows(krows_.size());
    for (size_t k = 0; k < krows_.size(); ++k)
      for (auto& t : lp_.rows[krows_[k]].terms)
        if (colPos[t.col] >= 0) rows[k].push_back({colPos[t.col], t.v});
    return kernel_.factor(std::move(rows), static_cast<int>(krows_.size()));
  }

  void values() {
    x_.assign(n_ + m_, Rational());
    for (int j = 0; j < n_; ++j)
      if (at_[j] != At::Basic) x_[j] = resting(j);
    std::vector<Rational> b(krows_.size());
    for (size_t k = 0; k < krows_.size(); ++k) {
      int i = krows_[k];
      x_[n_ + i] = resting(n_ + i);
      b[k] = x_[n_ + i];
      for (auto& t : lp_.rows[i].terms)
        if (at_[t.col] != At::Basic && !x_[t.col].isZero()) b[k] -= t.v * x_[t.col];
    }
    auto xc = kernel_.solve(std::move(b));
    for (size_t k = 0; k < kcols_.size(); ++k) x_[kcols_[k]] = std::move(xc[k]);
    for (int i = 0; i < m_; ++i)
      if (at_[n_ + i] == At::Basic) {
        Rational a;
        for (auto& t : lp_.rows[i].terms)
          if (!x_[t.col].isZero()) a += t.v * x_[t.col];
        x_[n_ + i] = std::move(a);
      }
  }

  // y for the given costs of basic variables; logicals may carry a cost in phase 1.
  void prices(const std::vector<Rational>& cost, bool phase1) {
    y_.assign(m_, Rational());
    // Logical i has column -e_i, so its reduced cost is cost + y_i, zero when basic.
    for (int i = 0; i < m_; ++i)
      if (at_[n_ + i] == At::Basic) y_[i] = -cost[n_ + i];
    std::vector<Rational> c(kcols_.size());
    for (size_t k = 0; k < kcols_.size(); ++k) {
      c[k] = cost[kcols_[k]];
      if (phase1)
        for (auto& [i, v] : colRows_[kcols_[k]])
          if (rowPos_[i] < 0 && !y_[i].isZero()) c[k] -= *v * y_[i];
    }
    auto yr = kernel_.solveT(std::move(c));
    for (size_t k = 0; k < krows_.size(); ++k) y_[krows_[k]] = std::move(yr[k]);
    d_.assign(n_ + m_, Rational());
    for (int j = 0; j < n_; ++j) {
      if (at_[j] == At::Basic) continue;
      Rational v = phase1 ? Rational() : cost[j];
      for (auto& [i, a] : colRows_[j])
        if (!y_[i].isZero()) v -= y_[i] * *a;
      d_[j] = std::move(v);
    }
    for (int i = 0; i < m_; ++i)
      if (at_[n_ + i] != At::Basic) d_[n_ + i] = y_[i];
  }

  // Change of every basic variable per unit increase of variable q.
  std::vector<Rational> direction(int q) {
    std::vector<Rational> b(krows_.size());
    if (q < n_) {
      for (auto& [i, v] : colRows_[q])
        if (rowPos_[i] >= 0) b[rowPos_[i]] = -*v;
    } else {
      b[rowPos_[q - n_]] = Rational(1);
    }
    auto z = kernel_.solve(std::move(b));
    std::vector<Rational> dir(n_ + m_);
    for (size_t k = 0; k < kcols_.size(); ++k) dir[kcols_[k]] = std::move(z[k]);
    if (q < n_) dir[q] = Rational(1);
    for (int i = 0; i < m_; ++i)
      if (at_[n_ + i] == At::Basic) {
        Rational a;
        for (auto& t : lp_.rows[i].terms)
          if (!dir[t.col].isZero()) a += t.v * dir[t.col];
        dir[n_ + i] = std::move(a);
      }
    if (q >= n_) dir[q] = Rational(1);
    return dir;
  }

  bool pivot(int q, bool phase1, ExactResult& r) {
    int sgn = d_[q].sign() < 0 ? 1 : -1;
    auto dir = direction(q);
    int leave = -1;
    Rational best;
    bool toUpper = false;
    for (int j = 0; j < n_ + m_; ++j) {
      if (at_[j] != At::Basic) continue;
      int s = dir[j].sign() * sgn;
      if (s == 0) continue;
      Rational rate = dir[j].abs();
      bool below = lo(j) && x_[j] < *lo(j), above = hi(j) && x_[j] > *hi(j);
      Rational room;
      bool up;
      if (s > 0) {
        if (above) continue;
        if (below) {
          room = *lo(j) - x_[j];
          up = false;
        } else if (hi(j)) {
          room = *hi(j) - x_[j];
          up = true;
        } else {
          continue;
        }
      } else {
        if (below) continue;
        if (above) {
          room = x_[j] - *hi(j);
          up = true;
        } else if (lo(j)) {
          room = x_[j] - *lo(j);
          up = false;
        } else {
          continue;
        }
      }
      Rational t = room / rate;
      if (leave < 0 || t < best) {
        leave = j;
        best = t;
        toUpper = up;
      }
    }
    if (lo(q) && hi(q)) {
      Rational range = *hi(q) - *lo(q);
      if (leave < 0 || range <= best) {
        at_[q] = at_[q] == At::Lower ? At::Upper : At::Lower;
        return true;
      }
    }
    if (leave < 0) {
      r.status = phase1 ? Status::Failed : Status::Unbounded;
      fill(r, phase1);
      r.ray.assign(dir.begin(), dir.begin() + n_);
      if (sgn < 0)
        for (auto& v : r.ray) v = -v;
      return false;
    }
    at_[leave] = toUpper ? At::Upper : At::Lower;
    at_[q] = At::Basic;
    if (!refactor()) {
      r.status = Status::Failed;
      return false;
    }
    return true;
  }

  void fill(ExactResult& r, bool phase1) {
    r.x.assign(x_.begin(), x_.begin() + n_);
    r.activity.assign(x_.begin() + n_, x_.end());
    r.basis.at = at_;
    r.obj = lp_.offset;
    for (int j = 0; j < n_; ++j) r.obj += lp_.cost[j] * r.x[j];
    if (phase1) {
      r.farkas = y_;
      if (!checkFarkas(lp_, r.farkas).empty())
        for (auto& v : r.farkas) v = -v;
    } else {
      r.y = y_;
      r.d.assign(d_.begin(), d_.begin() + n_);
    }
    for (auto& v : r.x) r.maxBits = std::max(r.maxBits, v.bits());
    for (auto& v : r.y) r.maxBits = std::max(r.maxBits, v.bits());
  }

  const ExactLp& lp_;
  int n_, m_;
  std::vector<At> at_;
  std::vector<int> kcols_, krows_, rowPos_;
  std::vector<std::vector<std::pair<int, const Rational*>>> colRows_;
  ExactKernel kernel_;
  std::vector<Rational> x_, y_, d_;
};

}  // namespace

ExactResult solveExact(const ExactLp& lp, const Basis& start, int maxPivots) {
  for (int j = 0; j < lp.n(); ++j)
    if (lp.lo[j] && lp.hi[j] && *lp.lo[j] > *lp.hi[j]) {
      ExactResult r;
      r.status = Status::Infeasible;
      r.farkas.assign(lp.m(), Rational());  // the bounds alone are contradictory
      return r;
    }
  for (auto& row : lp.rows)
    if (row.lo && row.hi && *row.lo > *row.hi) {
      ExactResult r;
      r.status = Status::Infeasible;
      r.farkas.assign(lp.m(), Rational());  // one row is contradictory by itself
      return r;
    }
  return Pivoter(lp, start).run(maxPivots);
}

std::string checkOptimal(const ExactLp& lp, const std::vector<Rational>& x, const std::vector<Rational>& y) {
  Rational primal = lp.offset;
  for (int j = 0; j < lp.n(); ++j) {
    if ((lp.lo[j] && x[j] < *lp.lo[j]) || (lp.hi[j] && x[j] > *lp.hi[j])) return "variable bound violated";
    primal += lp.cost[j] * x[j];
  }
  for (auto& r : lp.rows) {
    Rational a;
    for (auto& t : r.terms) a += t.v * x[t.col];
    if ((r.lo && a < *r.lo) || (r.hi && a > *r.hi)) return "row " + r.name + " violated";
  }
  auto bound = dualBound(lp, y);
  if (!bound) return "dual infeasible";
  if (*bound != primal) return "primal and dual objectives differ";
  return {};
}

std::optional<Rational> dualBound(const ExactLp& lp, const std::vector<Rational>& y) {
  std::vector<Rational> d = lp.cost;
  Rational v = lp.offset;
  for (int i = 0; i < lp.m(); ++i) {
    int s = y[i].sign();
    if (s == 0) continue;
    const Bound& b = s > 0 ? lp.rows[i].lo : lp.rows[i].hi;
    if (!b) return std::nullopt;
    v += y[i] * *b;
    for (auto& t : lp.rows[i].terms) d[t.col] -= y[i] * t.v;
  }
  for (int j = 0; j < lp.n(); ++j) {
    int s = d[j].sign();
    if (s == 0) continue;
    const Bound& b = s > 0 ? lp.lo[j] : lp.hi[j];
    if (!b) return std::nullopt;
    v += d[j] * *b;
  }
  return v;
}

std::string checkFarkas(const ExactLp& lp, const std::vector<Rational>& y) {
  for (int j = 0; j < lp.n(); ++j)
    if (lp.lo[j] && lp.hi[j] && *lp.lo[j] > *lp.hi[j]) return {};
  for (auto& row : lp.rows)
    if (row.lo && row.hi && *row.lo > *row.hi) return {};
  std::vector<Rational> c(lp.n());
  Rational sup;
  for (int i = 0; i < lp.m(); ++i) {
    int s = y[i].sign();
    if (s == 0) continue;
    const Bound& b = s > 0 ? lp.rows[i].lo : lp.rows[i].hi;
    if (!b) return "multiplier of row " + lp.rows[i].name + " has the wrong sign";
    sup -= y[i] * *b;
    for (auto& t : lp.rows[i].terms) c[t.col] += y[i] * t.v;
  }
  for (int j = 0; j < lp.n(); ++j) {
    int s = c[j].sign();
    if (s == 0) continue;
    const Bound& b = s > 0 ? lp.hi[j] : lp.lo[j];
    if (!b) return "combination leaves an unbounded variable";
    sup += c[j] * *b;
  }
  return sup.sign() < 0 ? std::string() : "combination is not contradictory";
}

std::string checkRay(const ExactLp& lp, const std::vector<Rational>& ray) {
  Rational c;
  for (int j = 0; j < lp.n(); ++j) {
    if ((lp.lo[j] && ray[j].sign() < 0) || (lp.hi[j] && ray[j].sign() > 0)) return "ray leaves a variable bound";
    c += lp.cost[j] * ray[j];
  }
  for (auto& r : lp.rows) {
    Rational a;
    for (auto& t : r.terms) a += t.v * ray[t.col];
    if ((r.lo && a.sign() < 0) || (r.hi && a.sign() > 0)) return "ray leaves row " + r.name;
  }
  return c.sign() < 0 ? std::string() : "ray does not improve the objective";
}

}  // namespace fg
