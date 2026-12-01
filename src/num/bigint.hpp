// Arbitrary precision signed integers: sign and magnitude, 32-bit limbs.
#pragma once
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace fg {

class BigInt {
 public:
  BigInt() = default;
  BigInt(long long v);
  static BigInt fromInt128(__int128 v);
  // Accepts an optional sign followed by decimal digits. Throws std::invalid_argument otherwise.
  static BigInt parse(std::string_view text);

  bool isZero() const { return mag_.empty(); }
  bool negative() const { return neg_; }
  bool isOne() const { return !neg_ && mag_.size() == 1 && mag_[0] == 1; }
  bool odd() const { return !mag_.empty() && (mag_[0] & 1U); }
  size_t bits() const;
  bool fitsInt64() const;
  int64_t toInt64() const;  // only when fitsInt64()
  // Correctly truncated mantissa and exponent: value is about m * 2^e with m in [0.5, 1).
  double frexp(long& e) const;
  std::string str() const;

  BigInt operator-() const;
  BigInt abs() const;
  friend BigInt operator+(const BigInt& a, const BigInt& b);
  friend BigInt operator-(const BigInt& a, const BigInt& b);
  friend BigInt operator*(const BigInt& a, const BigInt& b);
  // Truncated division, as in C.
  static void divMod(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r);
  friend BigInt operator/(const BigInt& a, const BigInt& b);
  friend BigInt operator%(const BigInt& a, const BigInt& b);
  static BigInt floorDiv(const BigInt& a, const BigInt& b);
  static BigInt gcd(BigInt a, BigInt b);
  BigInt shiftLeft(size_t n) const;
  BigInt shiftRight(size_t n) const;  // magnitude shift
  static BigInt pow10(unsigned n);
  // Floor of the square root of a nonnegative integer.
  static BigInt isqrt(const BigInt& a);

  static int compare(const BigInt& a, const BigInt& b);
  friend bool operator==(const BigInt& a, const BigInt& b) { return compare(a, b) == 0; }
  friend bool operator<(const BigInt& a, const BigInt& b) { return compare(a, b) < 0; }
  size_t limbs() const { return mag_.size(); }

 private:
  using Mag = std::vector<uint32_t>;
  static int cmpMag(const Mag& a, const Mag& b);
  static Mag addMag(const Mag& a, const Mag& b);
  static Mag subMag(const Mag& a, const Mag& b);  // a >= b
  static Mag mulMag(const Mag& a, const Mag& b);
  static Mag karatsuba(const Mag& a, const Mag& b);
  static uint32_t divSmall(Mag& a, uint32_t d);
  static void divModMag(const Mag& a, const Mag& b, Mag& q, Mag& r);
  static void trim(Mag& m);
  void fix() {
    trim(mag_);
    if (mag_.empty()) neg_ = false;
  }
  bool neg_ = false;
  Mag mag_;
};

}  // namespace fg
