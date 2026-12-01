#include "lp/iis.hpp"

#include "exact/exact_lp.hpp"
#include "lp/lp_solve.hpp"

namespace fg {

Problem subsystem(const Problem& p, const std::vector<IisMember>& members) {
  Problem q = p;
  q.quad.clear();
  q.offset = Rational();
  for (auto& c : q.cols) {
    c.cost = Rational();
    c.lo.reset();
    c.hi.reset();
  }
  for (auto& r : q.rows) {
    r.lo.reset();
    r.hi.reset();
  }
  for (auto& m : members) switch (m.kind) {
      case IisMember::RowLo: q.rows[m.index].lo = p.rows[m.index].lo; break;
      case IisMember::RowHi: q.rows[m.index].hi = p.rows[m.index].hi; break;
      case IisMember::ColLo: q.cols[m.index].lo = p.cols[m.index].lo; break;
      case IisMember::ColHi: q.cols[m.index].hi = p.cols[m.index].hi; break;
    }
  std::vector<Row> keep;
  for (auto& r : q.rows)
    if (r.lo || r.hi) keep.push_back(std::move(r));
  q.rows = std::move(keep);
  return q;
}

namespace {

ExactResult exactStatus(const Problem& q) {
  LpData d = LpData::from(q);
  LpOptions o;
  o.presolve = false;
  LpResult r = solveLp(d, o);
  return solveExact(ExactLp::from(q), r.basis, 50000);
}

// The members that carry weight in an exact infeasibility proof of the subsystem.
std::vector<IisMember> support(const Problem& p, const std::vector<IisMember>& members, const Problem& q,
                               const std::vector<Rational>& y) {
  for (size_t j = 0; j < q.cols.size(); ++j)
    if (q.cols[j].lo && q.cols[j].hi && *q.cols[j].lo > *q.cols[j].hi)
      return {{IisMember::ColLo, static_cast<int>(j)}, {IisMember::ColHi, static_cast<int>(j)}};
  for (size_t i = 0; i < p.rows.size(); ++i) {
    int k = static_cast<int>(i);
    auto has = [&](IisMember::Kind kind) {
      for (auto& m : members)
        if (m.kind == kind && m.index == k) return true;
      return false;
    };
    if (p.rows[i].lo && p.rows[i].hi && *p.rows[i].lo > *p.rows[i].hi && has(IisMember::RowLo) && has(IisMember::RowHi))
      return {{IisMember::RowLo, k}, {IisMember::RowHi, k}};
  }
  // q's rows are the rows of p that still have a side, in order.
  std::vector<int> back;
  std::vector<char> lo(p.rows.size(), 0), hi(p.rows.size(), 0);
  for (auto& m : members) {
    if (m.kind == IisMember::RowLo) lo[m.index] = 1;
    if (m.kind == IisMember::RowHi) hi[m.index] = 1;
  }
  for (size_t i = 0; i < p.rows.size(); ++i)
    if (lo[i] || hi[i]) back.push_back(static_cast<int>(i));
  std::vector<IisMember> out;
  std::vector<Rational> c(q.cols.size());
  for (size_t i = 0; i < y.size(); ++i) {
    if (y[i].isZero()) continue;
    out.push_back({y[i].sign() > 0 ? IisMember::RowLo : IisMember::RowHi, back[i]});
    for (auto& t : q.rows[i].terms) c[t.col] += y[i] * t.v;
  }
  for (size_t j = 0; j < c.size(); ++j) {
    if (c[j].sign() > 0) out.push_back({IisMember::ColHi, static_cast<int>(j)});
    if (c[j].sign() < 0) out.push_back({IisMember::ColLo, static_cast<int>(j)});
  }
  return out;
}

}  // namespace

Iis findIis(const Problem& p) {
  Iis r;
  std::vector<IisMember> all;
  for (size_t i = 0; i < p.rows.size(); ++i) {
    if (p.rows[i].lo) all.push_back({IisMember::RowLo, static_cast<int>(i)});
    if (p.rows[i].hi) all.push_back({IisMember::RowHi, static_cast<int>(i)});
  }
  for (size_t j = 0; j < p.cols.size(); ++j) {
    if (p.cols[j].lo) all.push_back({IisMember::ColLo, static_cast<int>(j)});
    if (p.cols[j].hi) all.push_back({IisMember::ColHi, static_cast<int>(j)});
  }
  Problem q = subsystem(p, all);
  ExactResult e = exactStatus(q);
  if (e.status != Status::Infeasible) return r;
  std::vector<IisMember> cur = support(p, all, q, e.farkas);
  for (size_t k = 0; k < cur.size();) {
    auto trial = cur;
    trial.erase(trial.begin() + static_cast<long>(k));
    Problem t = subsystem(p, trial);
    ExactResult s = exactStatus(t);
    if (s.status == Status::Infeasible) {
      // Earlier members were shown to be needed; they stay, so the scan position is kept.
      auto next = support(p, trial, t, s.farkas);
      size_t at = 0;
      while (at < k && at < next.size() && next[at].kind == cur[at].kind && next[at].index == cur[at].index) ++at;
      cur = std::move(next);
      k = at;
    } else if (s.status == Status::Optimal) {
      ++k;
    } else {
      return r;
    }
  }
  Problem last = subsystem(p, cur);
  ExactResult f = exactStatus(last);
  if (f.status != Status::Infeasible) return r;
  r.found = true;
  r.members = std::move(cur);
  r.farkas = f.farkas;
  return r;
}

}  // namespace fg
