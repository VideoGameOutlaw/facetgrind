// Primal heuristics: diving, feasibility pump, RINS and local branching.
#include <algorithm>
#include <cmath>

#include "mip/state.hpp"

namespace fg {

void Mip::rootHeuristics(Simplex& sx, const std::vector<double>& x) {
  tryPoint(x, "rounding");
  auto rounded = x;
  for (int dir : {0, 1}) {
    for (int j = 0; j < n_; ++j)
      if (isInt_[j]) rounded[j] = std::clamp(dir ? std::ceil(x[j] - 1e-9) : std::floor(x[j] + 1e-9), lo_[j], hi_[j]);
    tryPoint(rounded, "rounding");
  }
  dive(sx, 0, "fractional diving");
  dive(sx, 1, "lock diving");
  if (hasInc_) dive(sx, 2, "guided diving");
  if (!hasInc_) feasibilityPump(sx, x);
  if (o_.depth == 0 && hasInc_) subMip(x, false);
}

// Rule 0: least fractional. 1: side with fewer rows in the way. 2: towards the incumbent.
void Mip::dive(const Simplex& root, int rule, const char* who) {
  Simplex sx = root;
  SimplexOptions so;
  so.cutoff = cutoff();
  std::vector<double> x(sx.values().begin(), sx.values().begin() + n_);
  std::vector<int> down(n_, 0), up(n_, 0);
  for (auto& g : rows_) {
    if (g.cut) continue;
    for (auto [j, v] : g.terms) {
      if (g.lo > -kInf) ++(v > 0 ? down : up)[j];
      if (g.hi < kInf) ++(v > 0 ? up : down)[j];
    }
  }
  std::vector<double> lo = lo_, hi = hi_;
  int limit = 2 * n_ + 10;
  bool backtracked = false;
  for (int step = 0; step < limit; ++step) {
    if (integral(x)) {
      tryPoint(x, who);
      return;
    }
    int pick = -1;
    double best = 1e300;
    bool goUp = false;
    for (int j = 0; j < n_; ++j) {
      if (!isInt_[j]) continue;
      double f = x[j] - std::floor(x[j]);
      if (f < 1e-6 || f > 1 - 1e-6) continue;
      bool u;
      double score;
      if (rule == 0) {
        u = f > 0.5;
        score = std::min(f, 1 - f);
      } else if (rule == 1) {
        u = up[j] != down[j] ? up[j] < down[j] : f > 0.5;
        score = std::min(up[j], down[j]) + (u ? 1 - f : f);
      } else {
        u = incD_[j] > x[j];
        score = std::fabs(incD_[j] - x[j]);
      }
      if (score < best) {
        best = score;
        pick = j;
        goUp = u;
      }
    }
    if (pick < 0) return;
    double fl = std::floor(x[pick]);
    auto l2 = lo, h2 = hi;
    auto attempt = [&](bool u) {
      lo = l2;
      hi = h2;
      (u ? lo : hi)[pick] = u ? fl + 1 : fl;
      std::vector<BoundChange> ch;
      int br;
      bool bh;
      if (!propagate(lo, hi, {pick}, ch, br, bh)) return false;
      for (int j = 0; j < n_; ++j)
        if (lo[j] != sx.lower(j) || hi[j] != sx.upper(j)) sx.setColBounds(j, lo[j], hi[j]);
      Status s = sx.solve(so);
      return s == Status::Optimal;
    };
    if (!attempt(goUp)) {
      if (backtracked || !attempt(!goUp)) return;
      backtracked = true;
    }
    x.assign(sx.values().begin(), sx.values().begin() + n_);
  }
  st_.lpIterations += sx.iterations();
}

// Alternates between rounding and the nearest LP point.
void Mip::feasibilityPump(const Simplex& root, const std::vector<double>& x0) {
  Simplex sx = root;
  std::vector<double> x = x0, target(n_), last(n_, 1e300);
  SimplexOptions so;
  uint64_t seed = 88172645463325252ULL;
  for (int round = 0; round < 60; ++round) {
    for (int j = 0; j < n_; ++j) target[j] = isInt_[j] ? std::clamp(std::round(x[j]), lo_[j], hi_[j]) : x[j];
    bool same = true;
    for (int j = 0; j < n_; ++j)
      if (isInt_[j] && target[j] != last[j]) same = false;
    if (same) {  // cycle: flip some of the least certain entries
      for (int j = 0; j < n_; ++j) {
        if (!isInt_[j]) continue;
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        double r = static_cast<double>(seed >> 11) * 0x1.0p-53;
        if (std::fabs(x[j] - target[j]) + r * 0.5 > 0.45)
          target[j] = std::clamp(target[j] + (x[j] > target[j] ? 1 : -1), lo_[j], hi_[j]);
      }
    }
    last = target;
    if (tryPoint(target, "feasibility pump")) return;
    if (hasInc_) return;
    std::vector<double> c(n_, 0.0);
    for (int j = 0; j < n_; ++j) {
      if (!isInt_[j]) continue;
      if (target[j] <= lo_[j] + 1e-9) c[j] = 1;
      else if (target[j] >= hi_[j] - 1e-9) c[j] = -1;
      else c[j] = x[j] > target[j] ? 1 : x[j] < target[j] ? -1 : 0;
    }
    sx.setCost(c);
    if (sx.primal(so) != Status::Optimal) return;
    x.assign(sx.values().begin(), sx.values().begin() + n_);
    if (integral(x) && tryPoint(x, "feasibility pump")) return;
  }
}

// RINS fixes the integers on which the relaxation and the incumbent agree. Local branching
// instead limits the number of binaries that may differ from the incumbent.
void Mip::subMip(const std::vector<double>& x, bool localBranching) {
  if (!hasInc_ || o_.depth > 0 || o_.lazy) return;
  Problem q = p_;
  int fixed = 0, ints = 0;
  if (localBranching) {
    std::vector<Term> t;
    Rational rhs(10);
    for (int j = 0; j < n_; ++j) {
      if (!isInt_[j]) continue;
      if (lo_[j] != 0 || hi_[j] != 1) return;
      ++ints;
      if (inc_[j].isZero()) {
        t.push_back({j, Rational(1)});
      } else {
        t.push_back({j, Rational(-1)});
        rhs -= Rational(1);
      }
    }
    if (ints <= 12) return;
    q.addRow("local_branching", std::nullopt, rhs, std::move(t));
  } else {
    for (int j = 0; j < n_; ++j) {
      if (!isInt_[j]) continue;
      ++ints;
      if (std::fabs(x[j] - incD_[j]) < 1e-6) {
        q.cols[j].lo = q.cols[j].hi = inc_[j];
        ++fixed;
      }
    }
    if (fixed * 10 < ints * 4) return;
  }
  ++st_.subMips;
  MipOptions so = o_;
  so.depth = o_.depth + 1;
  so.threads = 1;
  so.proof = false;
  so.symmetry = false;
  so.probing = false;
  so.nodeLimit = 60;
  so.lazy = nullptr;
  so.starts = {inc_};
  MipResult r = solveMip(q, so);
  st_.lpIterations += r.stats.lpIterations;
  if (r.hasSolution) tryExact(r.x, localBranching ? "local branching" : "RINS");
}

}  // namespace fg
