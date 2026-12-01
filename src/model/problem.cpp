#include "model/problem.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace fg {

int Problem::addCol(std::string colName, Rational cost, Bound lo, Bound hi, bool integer) {
  cols.push_back({std::move(colName), std::move(cost), std::move(lo), std::move(hi), integer});
  return static_cast<int>(cols.size()) - 1;
}

void Problem::normalise(std::vector<Term>& t) {
  std::stable_sort(t.begin(), t.end(), [](const Term& a, const Term& b) { return a.col < b.col; });
  size_t w = 0;
  for (size_t i = 0; i < t.size();) {
    size_t j = i + 1;
    Rational v = std::move(t[i].v);
    while (j < t.size() && t[j].col == t[i].col) v += t[j++].v;
    int c = t[i].col;
    if (!v.isZero()) t[w++] = {c, std::move(v)};
    i = j;
  }
  t.resize(w);
}

int Problem::addRow(std::string rowName, Bound lo, Bound hi, std::vector<Term> terms) {
  normalise(terms);
  rows.push_back({std::move(rowName), std::move(lo), std::move(hi), std::move(terms)});
  return static_cast<int>(rows.size()) - 1;
}

bool Problem::hasIntegers() const {
  return std::any_of(cols.begin(), cols.end(), [](const Column& c) { return c.integer; });
}

size_t Problem::nonzeros() const {
  size_t k = 0;
  for (auto& r : rows) k += r.terms.size();
  return k;
}

Rational Problem::objective(const std::vector<Rational>& x) const {
  Rational v = offset;
  for (size_t j = 0; j < cols.size(); ++j)
    if (!cols[j].cost.isZero()) v += cols[j].cost * x[j];
  for (auto& q : quad) v += q.v * x[static_cast<size_t>(q.i)] * x[static_cast<size_t>(q.j)];
  return v;
}

std::string Problem::violation(const std::vector<Rational>& x) const {
  for (size_t j = 0; j < cols.size(); ++j) {
    auto& c = cols[j];
    if (c.lo && x[j] < *c.lo) return "variable " + c.name + " is below its lower bound";
    if (c.hi && x[j] > *c.hi) return "variable " + c.name + " is above its upper bound";
    if (c.integer && !x[j].isInteger()) return "variable " + c.name + " is not an integer";
  }
  for (auto& r : rows) {
    Rational a;
    for (auto& t : r.terms) a += t.v * x[static_cast<size_t>(t.col)];
    if (r.lo && a < *r.lo) return "row " + r.name + " is below its lower side";
    if (r.hi && a > *r.hi) return "row " + r.name + " is above its upper side";
  }
  return {};
}

LpData LpData::from(const Problem& p) {
  auto finite = [](const Rational& v) {
    double x = v.toDouble();
    if (!(std::fabs(x) < 1e100)) throw std::range_error("a coefficient is too large for floating point: " + v.str().substr(0, 20) + "...");
    return x;
  };
  LpData d;
  d.n = static_cast<int>(p.cols.size());
  d.m = static_cast<int>(p.rows.size());
  d.negated = p.maximize;
  double s = p.maximize ? -1 : 1;
  d.offset = s * finite(p.offset);
  auto get = [](const Bound& b, double inf) {
    if (!b) return inf;
    double v = b->toDouble();
    return std::clamp(v, -kInf, kInf);
  };
  for (auto& c : p.cols) {
    d.cost.push_back(s * finite(c.cost));
    d.lo.push_back(get(c.lo, -kInf));
    d.hi.push_back(get(c.hi, kInf));
  }
  d.rstart.push_back(0);
  for (auto& r : p.rows) {
    d.rlo.push_back(get(r.lo, -kInf));
    d.rhi.push_back(get(r.hi, kInf));
    for (auto& t : r.terms) {
      d.rindex.push_back(t.col);
      d.rvalue.push_back(finite(t.v));
    }
    d.rstart.push_back(static_cast<int>(d.rindex.size()));
  }
  d.start.assign(static_cast<size_t>(d.n) + 1, 0);
  for (int j : d.rindex) ++d.start[static_cast<size_t>(j) + 1];
  for (size_t j = 0; j < static_cast<size_t>(d.n); ++j) d.start[j + 1] += d.start[j];
  d.index.resize(d.rindex.size());
  d.value.resize(d.rindex.size());
  std::vector<int> pos(d.start.begin(), d.start.end() - 1);
  for (int i = 0; i < d.m; ++i)
    for (int k = d.rstart[static_cast<size_t>(i)]; k < d.rstart[static_cast<size_t>(i) + 1]; ++k) {
      auto j = static_cast<size_t>(d.rindex[static_cast<size_t>(k)]);
      auto at = static_cast<size_t>(pos[j]++);
      d.index[at] = i;
      d.value[at] = d.rvalue[static_cast<size_t>(k)];
    }
  return d;
}

void LpData::buildRows() {
  rstart.assign(static_cast<size_t>(m) + 1, 0);
  for (int i : index) ++rstart[static_cast<size_t>(i) + 1];
  for (size_t i = 0; i < static_cast<size_t>(m); ++i) rstart[i + 1] += rstart[i];
  rindex.resize(index.size());
  rvalue.resize(index.size());
  std::vector<int> pos(rstart.begin(), rstart.end() - 1);
  for (int j = 0; j < n; ++j)
    for (int k = start[static_cast<size_t>(j)]; k < start[static_cast<size_t>(j) + 1]; ++k) {
      auto i = static_cast<size_t>(index[static_cast<size_t>(k)]);
      auto at = static_cast<size_t>(pos[i]++);
      rindex[at] = j;
      rvalue[at] = value[static_cast<size_t>(k)];
    }
}

void LpData::appendRows(LpData& d, const std::vector<std::vector<std::pair<int, double>>>& rows,
                        const std::vector<double>& lo, const std::vector<double>& hi) {
  std::vector<std::vector<std::pair<int, double>>> extra(static_cast<size_t>(d.n));
  for (size_t r = 0; r < rows.size(); ++r)
    for (auto [j, v] : rows[r]) extra[static_cast<size_t>(j)].push_back({d.m + static_cast<int>(r), v});
  std::vector<int> st{0}, ix;
  std::vector<double> va;
  for (size_t j = 0; j < static_cast<size_t>(d.n); ++j) {
    for (int k = d.start[j]; k < d.start[j + 1]; ++k) {
      ix.push_back(d.index[static_cast<size_t>(k)]);
      va.push_back(d.value[static_cast<size_t>(k)]);
    }
    for (auto [i, v] : extra[j]) {
      ix.push_back(i);
      va.push_back(v);
    }
    st.push_back(static_cast<int>(ix.size()));
  }
  d.start = std::move(st);
  d.index = std::move(ix);
  d.value = std::move(va);
  d.m += static_cast<int>(rows.size());
  d.rlo.insert(d.rlo.end(), lo.begin(), lo.end());
  d.rhi.insert(d.rhi.end(), hi.begin(), hi.end());
  d.buildRows();
}

}  // namespace fg
