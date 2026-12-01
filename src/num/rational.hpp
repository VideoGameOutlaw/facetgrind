// Exact rationals. Values whose numerator and denominator fit in 63 bits are kept inline.
#pragma once
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>

#include "num/bigint.hpp"

namespace fg {

class Rational {
 public:
  Rational() = default;
  Rational(long long n) : n_(n) {
    if (n == INT64_MIN) promote();
  }
  Rational(int n) : n_(n) {}
  Rational(const BigInt& n, const BigInt& d);
  static Rational ratio(long long n, long long d) { return Rational(BigInt(n), BigInt(d)); }
  static Rational fromDouble(double v);  // exact value; throws if not finite
  // Decimal literals (12, -0.5, 1e-3, 2.5E+4) and fractions p/q. Throws std::invalid_argument.
  static Rational parse(std::string_view text);
  // Best approximation with denominator at most maxDen (continued fractions).
  static Rational approximate(double v, int64_t maxDen);

  Rational(const Rational& o) : n_(o.n_), d_(o.d_), big_(o.big_ ? std::make_unique<Big>(*o.big_) : nullptr) {}
  Rational(Rational&&) noexcept = default;
  Rational& operator=(const Rational& o) {
    if (this != &o) {
      n_ = o.n_;
      d_ = o.d_;
      big_ = o.big_ ? std::make_unique<Big>(*o.big_) : nullptr;
    }
    return *this;
  }
  Rational& operator=(Rational&&) noexcept = default;

  int sign() const { return big_ ? (big_->n.negative() ? -1 : 1) : (n_ > 0) - (n_ < 0); }
  bool isZero() const { return !big_ && n_ == 0; }
  bool isInteger() const { return big_ ? big_->d.isOne() : d_ == 1; }
  bool isOne() const { return !big_ && n_ == 1 && d_ == 1; }
  BigInt num() const { return big_ ? big_->n : BigInt(n_); }
  BigInt den() const { return big_ ? big_->d : BigInt(d_); }
  double toDouble() const;
  std::string str() const;  // "p" or "p/q"
  size_t bits() const { return num().bits() + den().bits(); }

  Rational operator-() const;
  Rational abs() const { return sign() < 0 ? -*this : *this; }
  Rational inverse() const;
  Rational floor() const;
  Rational ceil() const;
  Rational fractional() const { return *this - floor(); }

  friend Rational operator+(const Rational& a, const Rational& b);
  friend Rational operator-(const Rational& a, const Rational& b);
  friend Rational operator*(const Rational& a, const Rational& b);
  friend Rational operator/(const Rational& a, const Rational& b);
  Rational& operator+=(const Rational& b) { return *this = *this + b; }
  Rational& operator-=(const Rational& b) { return *this = *this - b; }
  Rational& operator*=(const Rational& b) { return *this = *this * b; }
  Rational& operator/=(const Rational& b) { return *this = *this / b; }

  static int compare(const Rational& a, const Rational& b);
  friend bool operator==(const Rational& a, const Rational& b) { return compare(a, b) == 0; }
  friend bool operator!=(const Rational& a, const Rational& b) { return compare(a, b) != 0; }
  friend bool operator<(const Rational& a, const Rational& b) { return compare(a, b) < 0; }
  friend bool operator>(const Rational& a, const Rational& b) { return compare(a, b) > 0; }
  friend bool operator<=(const Rational& a, const Rational& b) { return compare(a, b) <= 0; }
  friend bool operator>=(const Rational& a, const Rational& b) { return compare(a, b) >= 0; }

 private:
  struct Big {
    BigInt n, d;
  };
  static Rational from128(__int128 n, __int128 d);
  void set(BigInt n, BigInt d);  // reduces
  void promote() { big_ = std::make_unique<Big>(Big{BigInt(n_), BigInt(d_)}); }

  int64_t n_ = 0, d_ = 1;
  std::unique_ptr<Big> big_;
};

// A bound that may be absent (infinite).
using Bound = std::optional<Rational>;

}  // namespace fg
