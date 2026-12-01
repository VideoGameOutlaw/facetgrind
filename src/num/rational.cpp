#include "num/rational.hpp"

#include <cmath>
#include <numeric>
#include <stdexcept>

namespace fg {

namespace {
using i128 = __int128;
using u128 = unsigned __int128;

u128 gcd128(u128 a, u128 b) {
  while (b) {
    if (static_cast<uint64_t>(a >> 64) == 0 && static_cast<uint64_t>(b >> 64) == 0)
      return std::gcd(static_cast<uint64_t>(a), static_cast<uint64_t>(b));
    u128 t = a % b;
    a = b;
    b = t;
  }
  return a;
}
bool fits(i128 v) { return v <= INT64_MAX && v >= -static_cast<i128>(INT64_MAX); }
}  // namespace

Rational::Rational(const BigInt& n, const BigInt& d) { set(n, d); }

void Rational::set(BigInt n, BigInt d) {
  if (d.isZero()) throw std::domain_error("rational with zero denominator");
  if (d.negative()) {
    n = -n;
    d = -d;
  }
  BigInt g = BigInt::gcd(n, d);
  if (!g.isOne()) {
    n = n / g;
    d = d / g;
  }
  if (n.fitsInt64() && d.fitsInt64()) {
    n_ = n.toInt64();
    d_ = d.toInt64();
    big_.reset();
  } else {
    n_ = 0;
    d_ = 1;
    big_ = std::make_unique<Big>(Big{std::move(n), std::move(d)});
  }
}

Rational Rational::from128(i128 n, i128 d) {
  if (d < 0) {
    n = -n;
    d = -d;
  }
  if (d != 1) {
    u128 g = gcd128(n < 0 ? static_cast<u128>(-n) : static_cast<u128>(n), static_cast<u128>(d));
    if (g > 1) {
      n /= static_cast<i128>(g);
      d /= static_cast<i128>(g);
    }
  }
  Rational r;
  if (fits(n) && fits(d)) {
    r.n_ = static_cast<int64_t>(n);
    r.d_ = static_cast<int64_t>(d);
  } else {
    r.big_ = std::make_unique<Big>(Big{BigInt::fromInt128(n), BigInt::fromInt128(d)});
  }
  return r;
}

Rational Rational::fromDouble(double v) {
  if (!std::isfinite(v)) throw std::invalid_argument("not a finite number");
  int e = 0;
  double m = std::frexp(v, &e);
  auto mant = static_cast<int64_t>(std::ldexp(m, 53));
  e -= 53;
  if (e >= 0) return Rational(BigInt(mant).shiftLeft(static_cast<size_t>(e)), BigInt(1));
  return Rational(BigInt(mant), BigInt(1).shiftLeft(static_cast<size_t>(-e)));
}

Rational Rational::parse(std::string_view t) {
  auto slash = t.find('/');
  if (slash != std::string_view::npos) {
    BigInt d = BigInt::parse(t.substr(slash + 1));
    if (d.isZero()) throw std::invalid_argument("zero denominator");
    return Rational(BigInt::parse(t.substr(0, slash)), d);
  }
  std::string digits;
  size_t i = 0;
  if (i < t.size() && (t[i] == '+' || t[i] == '-')) {
    if (t[i] == '-') digits.push_back('-');
    ++i;
  }
  long exp10 = 0;
  bool any = false, dot = false;
  for (; i < t.size(); ++i) {
    char c = t[i];
    if (c >= '0' && c <= '9') {
      digits.push_back(c);
      any = true;
      if (dot) --exp10;
    } else if (c == '.' && !dot) {
      dot = true;
    } else {
      break;
    }
  }
  if (!any) throw std::invalid_argument("not a number");
  if (i < t.size() && (t[i] == 'e' || t[i] == 'E' || t[i] == 'd' || t[i] == 'D')) {
    ++i;
    bool neg = false;
    if (i < t.size() && (t[i] == '+' || t[i] == '-')) neg = t[i++] == '-';
    if (i == t.size()) throw std::invalid_argument("exponent has no digits");
    long e = 0;
    for (; i < t.size() && t[i] >= '0' && t[i] <= '9'; ++i) {
      e = e * 10 + (t[i] - '0');
      if (e > 4000) throw std::invalid_argument("exponent too large");
    }
    exp10 += neg ? -e : e;
  }
  if (i != t.size()) throw std::invalid_argument("trailing characters after number");
  BigInt n = BigInt::parse(digits);
  if (exp10 >= 0) return Rational(n * BigInt::pow10(static_cast<unsigned>(exp10)), BigInt(1));
  return Rational(n, BigInt::pow10(static_cast<unsigned>(-exp10)));
}

Rational Rational::approximate(double v, int64_t maxDen) {
  if (!std::isfinite(v)) throw std::invalid_argument("not a finite number");
  bool neg = v < 0;
  double x = std::fabs(v);
  if (x > 4e15) return fromDouble(v);
  int64_t p0 = 0, q0 = 1, p1 = 1, q1 = 0;
  double rest = x;
  for (int k = 0; k < 64; ++k) {
    double fl = std::floor(rest);
    auto a = static_cast<int64_t>(fl);
    i128 p2 = static_cast<i128>(a) * p1 + p0, q2 = static_cast<i128>(a) * q1 + q0;
    if (q2 > maxDen || !fits(p2)) break;
    p0 = p1; q0 = q1;
    p1 = static_cast<int64_t>(p2);
    q1 = static_cast<int64_t>(q2);
    double frac = rest - fl;
    if (frac < 1e-12 || static_cast<double>(p1) / static_cast<double>(q1) == x) break;
    rest = 1 / frac;
    if (rest > 4e15) break;
  }
  return ratio(neg ? -p1 : p1, q1);
}

double Rational::toDouble() const {
  if (!big_) {
    if (d_ == 1) return static_cast<double>(n_);
    constexpr int64_t lim = 1LL << 53;
    if (n_ <= lim && n_ >= -lim && d_ <= lim) return static_cast<double>(n_) / static_cast<double>(d_);
  }
  // Scale so that the quotient has 66 bits, then round once.
  BigInt n = num(), d = den();
  if (n.isZero()) return 0;
  long shift = static_cast<long>(d.bits()) - static_cast<long>(n.bits()) + 66;
  if (shift > 0) n = n.shiftLeft(static_cast<size_t>(shift));
  else d = d.shiftLeft(static_cast<size_t>(-shift));
  BigInt q, r;
  BigInt::divMod(n, d, q, r);
  if (!r.isZero()) q = q.shiftLeft(1) + BigInt(n.negative() ? -1 : 1), ++shift;
  long e = 0;
  double m = q.frexp(e);
  long ex = e - shift;
  if (ex > 2000) return m < 0 ? -HUGE_VAL : HUGE_VAL;
  if (ex < -2000) return 0;
  return std::ldexp(m, static_cast<int>(ex));
}

std::string Rational::str() const {
  if (big_) return big_->d.isOne() ? big_->n.str() : big_->n.str() + "/" + big_->d.str();
  return d_ == 1 ? std::to_string(n_) : std::to_string(n_) + "/" + std::to_string(d_);
}

Rational Rational::operator-() const {
  Rational r = *this;
  r.n_ = -r.n_;
  if (r.big_) r.big_->n = -r.big_->n;
  return r;
}

Rational Rational::inverse() const {
  if (isZero()) throw std::domain_error("inverse of zero");
  if (!big_) return from128(d_, n_);
  Rational r;
  r.set(big_->d, big_->n);
  return r;
}

Rational Rational::floor() const {
  if (isInteger()) return *this;
  if (!big_) return Rational(static_cast<long long>(n_ / d_ - (n_ < 0 ? 1 : 0)));
  return Rational(BigInt::floorDiv(big_->n, big_->d), BigInt(1));
}

Rational Rational::ceil() const { return -((-*this).floor()); }

Rational operator+(const Rational& a, const Rational& b) {
  if (!a.big_ && !b.big_) {
    if (a.d_ == b.d_) return Rational::from128(static_cast<i128>(a.n_) + b.n_, a.d_);
    i128 n = static_cast<i128>(a.n_) * b.d_ + static_cast<i128>(b.n_) * a.d_;
    return Rational::from128(n, static_cast<i128>(a.d_) * b.d_);
  }
  if (a.isZero()) return b;
  if (b.isZero()) return a;
  Rational r;
  r.set(a.num() * b.den() + b.num() * a.den(), a.den() * b.den());
  return r;
}

Rational operator-(const Rational& a, const Rational& b) {
  if (!a.big_ && !b.big_) {
    if (a.d_ == b.d_) return Rational::from128(static_cast<i128>(a.n_) - b.n_, a.d_);
    i128 n = static_cast<i128>(a.n_) * b.d_ - static_cast<i128>(b.n_) * a.d_;
    return Rational::from128(n, static_cast<i128>(a.d_) * b.d_);
  }
  return a + (-b);
}

Rational operator*(const Rational& a, const Rational& b) {
  if (!a.big_ && !b.big_)
    return Rational::from128(static_cast<i128>(a.n_) * b.n_, static_cast<i128>(a.d_) * b.d_);
  if (a.isZero() || b.isZero()) return {};
  Rational r;
  r.set(a.num() * b.num(), a.den() * b.den());
  return r;
}

Rational operator/(const Rational& a, const Rational& b) {
  if (b.isZero()) throw std::domain_error("division by zero");
  if (!a.big_ && !b.big_)
    return Rational::from128(static_cast<i128>(a.n_) * b.d_, static_cast<i128>(a.d_) * b.n_);
  Rational r;
  r.set(a.num() * b.den(), a.den() * b.num());
  return r;
}

int Rational::compare(const Rational& a, const Rational& b) {
  if (!a.big_ && !b.big_) {
    i128 l = static_cast<i128>(a.n_) * b.d_, r = static_cast<i128>(b.n_) * a.d_;
    return (l > r) - (l < r);
  }
  int sa = a.sign(), sb = b.sign();
  if (sa != sb) return sa < sb ? -1 : 1;
  return BigInt::compare(a.num() * b.den(), b.num() * a.den());
}

}  // namespace fg
