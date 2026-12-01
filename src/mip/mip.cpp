#include <algorithm>
#include <chrono>
#include <cmath>
#include <numeric>

#include "exact/exact_lp.hpp"
#include "lp/lp_solve.hpp"
#include "mip/state.hpp"

namespace fg {

namespace {
double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
}  // namespace

double Mip::seconds() const { return now() - startTime_; }

Mip::Mip(const Problem& p, const MipOptions& o)
    : p_(p), o_(o), n_(static_cast<int>(p.cols.size())), log_(p), startTime_(now()) {
  lp_ = LpData::from(p);
  cost_ = lp_.cost;
  offset_ = lp_.offset;
  for (auto& c : p.cols) isInt_.push_back(c.integer);
  for (int j = 0; j < n_; ++j) {  // integer bounds may have been rounded by the log
    if (log_.loOf(j)) lp_.lo[j] = log_.loOf(j)->toDouble();
    if (log_.hiOf(j)) lp_.hi[j] = log_.hiOf(j)->toDouble();
  }
  lo_ = lp_.lo;
  hi_ = lp_.hi;
  pseudo_.resize(n_);
  colRows_.resize(n_);
  for (auto& r : p.rows) {
    int idLo, idHi;
    log_.addRow(r, idLo, idHi);
    int g = addRow(r, idLo, idHi, false, false);
    rows_[g].lpIndex = g;
    lpRows_.push_back(g);
  }
  // Spacing of objective values.
  bool grid = true;
  BigInt num, den(1);
  for (auto& c : p.cols) {
    if (c.cost.isZero()) continue;
    if (!c.integer) {
      grid = false;
      break;
    }
    BigInt l = den / BigInt::gcd(den, c.cost.den()) * c.cost.den();
    den = std::move(l);
  }
  if (grid) {
    for (auto& c : p.cols)
      if (!c.cost.isZero()) num = BigInt::gcd(num, (c.cost * Rational(den, BigInt(1))).num());
    if (num.isZero()) num = BigInt(1);
    if (den.bits() < 40 && num.bits() < 40) objGrid_ = Rational(num, den);
  }
}

int Mip::addRow(const Row& r, int idLo, int idHi, bool cut, bool lazy) {
  GlobalRow g;
  g.exact = r;
  for (auto& t : r.terms) g.terms.push_back({t.col, t.v.toDouble()});
  if (r.lo) g.lo = r.lo->toDouble();
  if (r.hi) g.hi = r.hi->toDouble();
  g.idLo = idLo;
  g.idHi = idHi;
  g.cut = cut;
  g.lazy = lazy;
  int at = static_cast<int>(rows_.size());
  for (auto [j, v] : g.terms) colRows_[j].push_back({at, v});
  rows_.push_back(std::move(g));
  return at;
}

void Mip::rebuildLp() {
  LpData d;
  d.n = n_;
  d.cost = cost_;
  d.lo = lo_;
  d.hi = hi_;
  d.offset = offset_;
  d.start.assign(static_cast<size_t>(n_) + 1, 0);
  std::vector<std::vector<std::pair<int, double>>> cols(n_);
  d.m = static_cast<int>(lpRows_.size());
  for (int i = 0; i < d.m; ++i) {
    auto& g = rows_[lpRows_[i]];
    g.lpIndex = i;
    d.rlo.push_back(g.lo);
    d.rhi.push_back(g.hi);
    for (auto [j, v] : g.terms) cols[j].push_back({i, v});
  }
  for (int j = 0; j < n_; ++j) {
    for (auto [i, v] : cols[j]) {
      d.index.push_back(i);
      d.value.push_back(v);
    }
    d.start[j + 1] = static_cast<int>(d.index.size());
  }
  d.buildRows();
  lp_ = std::move(d);
}

std::vector<double> Mip::rowDuals(const std::vector<double>& y) const {
  std::vector<double> r(rows_.size(), 0.0);
  for (size_t i = 0; i < y.size(); ++i) r[lpRows_[i]] = y[i];
  return r;
}

bool Mip::integral(const std::vector<double>& x, double tol) const {
  for (int j = 0; j < n_; ++j)
    if (isInt_[j] && std::fabs(x[j] - std::round(x[j])) > tol) return false;
  return true;
}

double Mip::cutoff() const {
  if (!hasInc_) return kInf;
  if (!objGrid_.isZero()) return incVal_ - objGrid_.toDouble() * (1 - 1e-6);
  return incVal_ - 1e-9 * std::max(1.0, std::fabs(incVal_));
}

std::vector<Row> Mip::askLazy(const std::vector<double>& x, bool isIntegral) {
  if (!o_.lazy) return {};
  return o_.lazy(x, isIntegral);
}

bool Mip::addLazy(const std::vector<Row>& found) {
  if (found.empty()) return false;
  for (auto r : found) {
    r.name = "lazy_" + std::to_string(st_.lazyRows++);
    Problem::normalise(r.terms);
    int idLo, idHi;
    log_.addRow(r, idLo, idHi);
    lazyRows_.push_back(r);
    int g = addRow(r, idLo, idHi, false, true);
    rows_[g].lpIndex = static_cast<int>(lpRows_.size());
    lpRows_.push_back(g);
  }
  rebuildLp();
  return true;
}

// The point must satisfy the model exactly.
bool Mip::tryExact(const std::vector<Rational>& x, const char* who) {
  Rational v = p_.objective(x);
  if (p_.maximize) v = -v;
  if (hasInc_ && v >= incObj_) return false;
  if (!p_.violation(x).empty()) return false;
  std::vector<double> xd(n_);
  for (int j = 0; j < n_; ++j) xd[j] = x[j].toDouble();
  if (o_.lazy) {
    auto rows = askLazy(xd, true);
    if (!rows.empty()) {
      addLazy(rows);
      improvedDuringProof_ = true;
      return false;
    }
  }
  hasInc_ = true;
  inc_ = x;
  incD_ = std::move(xd);
  incObj_ = v;
  incVal_ = v.toDouble();
  improvedDuringProof_ = true;
  st_.heuristicsWon = who;
  return true;
}

// Rounds the integers; continuous variables are then recomputed by an exact LP.
bool Mip::tryPoint(const std::vector<double>& x, const char* who) {
  std::vector<Rational> q(n_);
  bool continuous = false;
  double obj = offset_;
  for (int j = 0; j < n_; ++j) {
    if (isInt_[j]) {
      double r = std::round(x[j]);
      if (std::fabs(r) > 1e15 || r < lo_[j] - 0.5 || r > hi_[j] + 0.5) return false;
      q[j] = Rational(static_cast<long long>(r));
      obj += cost_[j] * r;
    } else {
      continuous = true;
      obj += cost_[j] * x[j];
    }
  }
  if (hasInc_ && obj > incVal_ - 1e-12 * std::max(1.0, std::fabs(incVal_))) {
    if (!continuous || obj > incVal_ + 1e-6 * std::max(1.0, std::fabs(incVal_))) return false;
  }
  if (!continuous) return tryExact(q, who);
  ExactLp e = ExactLp::from(p_);
  LpData d = lp_;
  if (d.m != static_cast<int>(p_.rows.size())) d = LpData::from(p_);
  d.lo = lo_;
  d.hi = hi_;
  for (int j = 0; j < n_; ++j)
    if (isInt_[j]) {
      e.lo[j] = e.hi[j] = q[j];
      d.lo[j] = d.hi[j] = q[j].toDouble();
    }
  Simplex sx;
  sx.load(d);
  SimplexOptions so;
  if (sx.solve(so) != Status::Optimal) return false;
  ExactResult r = solveExact(e, sx.basis(), 200);
  if (r.status != Status::Optimal) return false;
  return tryExact(r.x, who);
}

// Cutting plane loop at the root. Returns false when the LP becomes infeasible.
bool Mip::cutLoop(Simplex& sx, std::vector<double>& x) {
  SimplexOptions so;
  double last = sx.objective();
  int flat = 0;
  for (int round = 0; round < 20; ++round) {
    if (integral(x)) break;
    std::vector<CutCand> cand;
    if (o_.cutMask != 0 && o_.cuts) separate(sx, x, cand);
    std::stable_sort(cand.begin(), cand.end(), [](const CutCand& a, const CutCand& b) { return a.score > b.score; });
    std::vector<CutCand> chosen;
    size_t cap = 20 + static_cast<size_t>(n_) / 8;
    for (auto& c : cand) {
      if (chosen.size() >= cap) break;
      // Skip near-parallel cuts.
      bool parallel = false;
      const Derived& dc = log_.at(c.id);
      double nc = 0;
      for (auto& t : dc.terms) nc += t.v.toDouble() * t.v.toDouble();
      for (auto& k : chosen) {
        const Derived& dk = log_.at(k.id);
        double nk = 0, dot = 0;
        size_t a = 0, b = 0;
        for (auto& t : dk.terms) nk += t.v.toDouble() * t.v.toDouble();
        while (a < dc.terms.size() && b < dk.terms.size()) {
          if (dc.terms[a].col < dk.terms[b].col) ++a;
          else if (dc.terms[a].col > dk.terms[b].col) ++b;
          else dot += dc.terms[a++].v.toDouble() * dk.terms[b++].v.toDouble();
        }
        if (std::fabs(dot) > 0.95 * std::sqrt(nc * nk)) parallel = true;
      }
      if (!parallel) chosen.push_back(c);
    }
    auto lazies = askLazy(x, false);
    if (chosen.empty() && lazies.empty()) break;
    Basis basis = sx.basis();
    for (auto& c : chosen) {
      const Derived d = log_.at(c.id);
      Row r;
      r.name = cutName(c.kind);
      r.terms = d.terms;
      if (d.sense == Sense::Ge) r.lo = d.rhs;
      else r.hi = d.rhs;
      int g = addRow(r, d.sense == Sense::Ge ? c.id : -1, d.sense == Sense::Le ? c.id : -1, true, false);
      rows_[g].lpIndex = static_cast<int>(lpRows_.size());
      lpRows_.push_back(g);
      basis.at.push_back(At::Basic);
    }
    for (size_t i = 0; i < lazies.size(); ++i) basis.at.push_back(At::Basic);
    if (!addLazy(lazies)) rebuildLp();
    sx.load(lp_);
    sx.setBasis(basis);
    Status s = sx.solve(so);
    st_.lpIterations += sx.iterations();
    if (s != Status::Optimal) return s != Status::Infeasible;
    // Slack cuts leave the LP.
    basis = sx.basis();
    std::vector<int> keep;
    Basis kb;
    kb.at.assign(basis.at.begin(), basis.at.begin() + n_);
    bool dropped = false;
    for (size_t i = 0; i < lpRows_.size(); ++i) {
      auto& g = rows_[lpRows_[i]];
      if (g.cut && basis.at[n_ + i] == At::Basic) {
        g.lpIndex = -1;
        dropped = true;
      } else {
        keep.push_back(lpRows_[i]);
        kb.at.push_back(basis.at[n_ + i]);
      }
    }
    if (dropped) {
      lpRows_ = std::move(keep);
      rebuildLp();
      sx.load(lp_);
      sx.setBasis(kb);
      s = sx.solve(so);
      if (s != Status::Optimal) return s != Status::Infeasible;
    }
    x.assign(sx.values().begin(), sx.values().begin() + n_);
    double obj = sx.objective();
    flat = obj - last < 5e-4 * (1 + std::fabs(last)) ? flat + 1 : 0;
    last = obj;
    if (flat >= 3 && lazies.empty()) break;
    if (seconds() > o_.timeLimit) break;
  }
  // Rows that left the LP no longer help propagation much: drop the unused cuts.
  std::vector<GlobalRow> live;
  std::vector<int> map(rows_.size(), -1);
  for (size_t r = 0; r < rows_.size(); ++r)
    if (!rows_[r].cut || rows_[r].lpIndex >= 0) {
      map[r] = static_cast<int>(live.size());
      live.push_back(std::move(rows_[r]));
    }
  rows_ = std::move(live);
  for (int& g : lpRows_) g = map[g];
  for (int& e : edgeRow_) e = map[e];
  for (auto& c : colRows_) c.clear();
  for (size_t r = 0; r < rows_.size(); ++r)
    for (auto [j, v] : rows_[r].terms) colRows_[j].push_back({static_cast<int>(r), v});
  for (auto& g : rows_) st_.cutsKept += g.cut;
  return true;
}

void Mip::separate(Simplex& sx, const std::vector<double>& x, std::vector<CutCand>& out) {
  auto on = [&](unsigned k) { return (o_.cutMask >> k & 1U) != 0; };
  if (on(kGomory)) separateGomory(sx, x, out);
  if (on(kMir)) separateMir(x, out, false);
  if (on(kFlowCover)) separateMir(x, out, true);
  if (on(kCover)) separateCover(x, out);
  if (on(kClique)) separateClique(x, out);
  if (on(kZeroHalf)) separateZeroHalf(x, out);
}

MipResult Mip::run() {
  MipResult res;
  auto finish = [&](MipResult::Status s) {
    res.status = s;
    res.hasSolution = hasInc_;
    if (hasInc_) {
      res.x = inc_;
      res.obj = p_.objective(inc_);
    }
    res.lazyRows = lazyRows_;
    res.stats = st_;
    return res;
  };
  bool dead = false;
  for (int j = 0; j < n_ && !dead; ++j)
    if (log_.loOf(j) && log_.hiOf(j) && *log_.loOf(j) > *log_.hiOf(j)) {
      absurd_ = log_.lin({{log_.loId(j), Rational(1)}, {log_.hiId(j), Rational(-1)}});
      dead = true;
    }
  for (auto& g : rows_)
    if (!dead && g.idLo >= 0 && g.idHi >= 0 && g.idLo != g.idHi && *g.exact.lo > *g.exact.hi) {
      absurd_ = log_.lin({{g.idLo, Rational(1)}, {g.idHi, Rational(-1)}});
      dead = true;
    }
  if (!dead) {
    for (auto& s : o_.starts) tryExact(s, "start");
    dead = !rootPropagate();
  }
  if (!dead && o_.probing) dead = !probe() || !rootPropagate();
  if (!dead && o_.symmetry && !o_.proof && !o_.lazy && o_.depth == 0) findSymmetry();
  // improvedDuringProof_ only matters once the search is over.
  TreeNode root;
  if (dead) {
    tree_.push_back(root);
  } else {
    buildEdges();
    rebuildLp();
    Simplex sx;
    sx.load(lp_);
    SimplexOptions so;
    Status s = sx.solve(so);
    st_.lpIterations += sx.iterations();
    if (s == Status::Unbounded) {
      // With rational data the problem is unbounded if it is feasible at all.
      Problem q = p_;
      for (auto& c : q.cols) c.cost = Rational();
      MipResult f = solveMip(q, o_);
      if (f.status != MipResult::Status::Optimal) return f;
      inc_ = f.x;
      hasInc_ = true;
      return finish(MipResult::Status::Unbounded);
    }
    if (s == Status::Optimal) {
      st_.rootBound = sx.objective();
      std::vector<double> x(sx.values().begin(), sx.values().begin() + n_);
      bool ok = cutLoop(sx, x);
      if (ok) {
        st_.rootBoundWithCuts = sx.objective();
        if (o_.heuristics && !integral(x)) rootHeuristics(sx, x);
      }
    }
    tree_.push_back(root);
    search();
  }
  bool complete = tree_.empty() ? false : true;
  for (auto& t : tree_)
    if (t.col == -2) complete = false;  // an open node
  if (!complete) {
    res.bound = p_.maximize ? -openBound_ : openBound_;
    return finish(MipResult::Status::Limit);
  }
  if (o_.proof) {
    int item = -1;
    for (int round = 0; round < 200; ++round) {
      improvedDuringProof_ = false;
      int mark = log_.size();
      Rational target = incObj_ - (p_.maximize ? -p_.offset : p_.offset);
      item = dead && !hasInc_ ? absurd_ : certify(hasInc_ ? &target : nullptr);
      if (!improvedDuringProof_) break;
      // A better point or a new lazy row turned up: start over. Lazy rows live in the log.
      if (lazyRows_.empty()) log_.rollback(mark);
      item = -1;
    }
    if (item < 0) {
      finish(MipResult::Status::Limit);
      return res;
    }
    Rational target = incObj_ - (p_.maximize ? -p_.offset : p_.offset);
    res.proof = log_.write(item, hasInc_ ? &inc_ : nullptr, hasInc_ ? &target : nullptr, &st_.proofLines);
    st_.proofBytes = res.proof.size();
  }
  res.bound = hasInc_ ? p_.objective(inc_).toDouble() : 0;
  return finish(hasInc_ ? MipResult::Status::Optimal : MipResult::Status::Infeasible);
}

namespace {
// In a row of integer variables whose smallest integer coefficients pass ten million, a violation
// of one unit is below what the floating point tolerances resolve.
bool needsExactLeaves(const Problem& p) {
  const BigInt limit(10'000'000);
  for (auto& r : p.rows) {
    BigInt den(1), gcd;
    bool pure = !r.terms.empty();
    for (auto& t : r.terms) {
      pure = pure && p.cols[static_cast<size_t>(t.col)].integer;
      den = den * (t.v.den() / BigInt::gcd(den, t.v.den()));
    }
    if (!pure) continue;
    for (auto& t : r.terms) gcd = BigInt::gcd(gcd, t.v.num() * (den / t.v.den()));
    for (auto& t : r.terms)
      if (limit < (t.v.num() * (den / t.v.den()) / gcd).abs()) return true;
  }
  return false;
}
}  // namespace

MipResult solveMip(const Problem& p, const MipOptions& o) {
  if (o.proof || o.depth > 0 || !needsExactLeaves(p)) return Mip(p, o).run();
  MipOptions exact = o;
  exact.proof = true;
  MipResult r = Mip(p, exact).run();
  r.proof.clear();
  return r;
}

}  // namespace fg
