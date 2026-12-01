// Factorisation, Forrest-Tomlin updates and sparse solves against direct residuals.
#include <algorithm>
#include <cmath>
#include <random>

#include "check.hpp"
#include "lp/lu.hpp"

using namespace fg;

static std::mt19937 rng(11);
static double uni() { return std::uniform_real_distribution<double>(-1, 1)(rng); }

static LpData randomMatrix(int m, int n, double density) {
  Problem p;
  for (int j = 0; j < n; ++j) p.addCol("x", Rational(), Rational(0), std::nullopt, false);
  for (int i = 0; i < m; ++i) {
    std::vector<Term> t;
    for (int j = 0; j < n; ++j)
      if (uni() * 0.5 + 0.5 < density) t.push_back({j, Rational::fromDouble(std::round(uni() * 1000) / 64)});
    p.addRow("r", Rational(0), std::nullopt, std::move(t));
  }
  return LpData::from(p);
}

static std::vector<double> column(const LpData& d, int j) {
  std::vector<double> c(d.m, 0.0);
  if (j >= d.n) c[j - d.n] = -1;
  else
    for (int k = d.start[j]; k < d.start[j + 1]; ++k) c[d.index[k]] = d.value[k];
  return c;
}

static double residualF(const LpData& d, const std::vector<int>& basis, const std::vector<double>& x, std::vector<double> b) {
  for (int s = 0; s < d.m; ++s) {
    auto c = column(d, basis[s]);
    for (int i = 0; i < d.m; ++i) b[i] -= c[i] * x[s];
  }
  double r = 0;
  for (double v : b) r = std::max(r, std::fabs(v));
  return r;
}
static double residualB(const LpData& d, const std::vector<int>& basis, const std::vector<double>& y, const std::vector<double>& c) {
  double r = 0;
  for (int s = 0; s < d.m; ++s) {
    auto a = column(d, basis[s]);
    double v = -c[s];
    for (int i = 0; i < d.m; ++i) v += a[i] * y[i];
    r = std::max(r, std::fabs(v));
  }
  return r;
}

int main() {
  long updates = 0, attempts = 0;
  for (int round = 0; round < testing::scaled(120); ++round) {
    int m = 1 + static_cast<int>(rng() % 70);
    LpData d = randomMatrix(m, m + 20, round % 3 == 0 ? 0.6 : 3.0 / m);
    std::vector<int> basis;
    for (int i = 0; i < m; ++i) basis.push_back(static_cast<int>(rng() % 2) ? d.n + i : i);
    Lu lu;
    lu.factor(d, basis);  // dependent columns are replaced, so the basis is nonsingular now
    std::vector<char> in(d.n + m, 0);
    for (int j : basis) in[j] = 1;
    auto test = [&](double tol) {
      SVec x;
      x.resize(m);
      std::vector<double> b(m, 0.0);
      int nz = rng() % 2 ? 1 : m;
      for (int k = 0; k < nz; ++k) b[rng() % m] = uni();
      for (int i = 0; i < m; ++i)
        if (b[i] != 0) x.a[i] = b[i], x.idx.push_back(i);
      SVec y = x;
      lu.ftran(x);
      double mag = 1;
      for (double v : x.a) mag = std::max(mag, std::fabs(v));
      CHECK(residualF(d, basis, x.a, b) <= tol * mag);
      lu.btran(y);
      mag = 1;
      for (double v : y.a) mag = std::max(mag, std::fabs(v));
      CHECK(residualB(d, basis, y.a, b) <= tol * mag);
      if (x.sparse)  // the index list must cover the nonzeros
        for (int i = 0; i < m; ++i)
          if (x.a[i] != 0) CHECK(std::find(x.idx.begin(), x.idx.end(), i) != x.idx.end());
    };
    test(1e-9);
    for (int step = 0; step < 60; ++step) {
      int q = static_cast<int>(rng() % (d.n + m));
      if (in[q]) continue;
      SVec c;
      c.resize(m);
      auto dense = column(d, q);
      for (int i = 0; i < m; ++i)
        if (dense[i] != 0) c.a[i] = dense[i], c.idx.push_back(i);
      lu.ftran(c, true);
      int r = -1;
      for (int s = 0; s < m; ++s)
        if (std::fabs(c.a[s]) > 0.05 && (r < 0 || rng() % 3 == 0)) r = s;
      if (r < 0) continue;
      in[basis[r]] = 0;
      basis[r] = q;
      in[q] = 1;
      ++attempts;
      if (!lu.update(r, c.a[r])) lu.factor(d, basis);
      else ++updates;
      if (step % 5 == 0) test(1e-6);
    }
    test(1e-6);
  }
  CHECK(attempts > 0 && updates * 10 > attempts * 9);
  // Dependent columns must be reported and replaced.
  Problem p;
  for (int j = 0; j < 3; ++j) p.addCol("x", Rational(), Rational(0), std::nullopt, false);
  p.addRow("a", Rational(0), std::nullopt, {{0, Rational(1)}, {1, Rational(2)}, {2, Rational(1)}});
  p.addRow("b", Rational(0), std::nullopt, {{0, Rational(2)}, {1, Rational(4)}, {2, Rational(1)}});
  LpData d = LpData::from(p);
  std::vector<int> basis{0, 1};
  Lu lu;
  CHECK(lu.factor(d, basis).size() == 1);
  CHECK(basis[0] >= 0 && basis[1] >= 0 && basis[0] != basis[1]);
  return testing::report("lu");
}
