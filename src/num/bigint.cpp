#include "num/bigint.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <stdexcept>

namespace fg {

BigInt::BigInt(long long v) : neg_(v < 0) {
  uint64_t u = v < 0 ? 0 - static_cast<uint64_t>(v) : static_cast<uint64_t>(v);
  while (u) {
    mag_.push_back(static_cast<uint32_t>(u));
    u >>= 32;
  }
}

BigInt BigInt::fromInt128(__int128 v) {
  BigInt r;
  r.neg_ = v < 0;
  unsigned __int128 u = v < 0 ? 0 - static_cast<unsigned __int128>(v) : static_cast<unsigned __int128>(v);
  while (u) {
    r.mag_.push_back(static_cast<uint32_t>(u));
    u >>= 32;
  }
  return r;
}

void BigInt::trim(Mag& m) {
  while (!m.empty() && m.back() == 0) m.pop_back();
}

BigInt BigInt::parse(std::string_view t) {
  BigInt r;
  size_t i = 0;
  bool neg = false;
  if (i < t.size() && (t[i] == '-' || t[i] == '+')) neg = t[i++] == '-';
  if (i == t.size()) throw std::invalid_argument("empty integer");
  while (i < t.size()) {
    uint32_t chunk = 0, scale = 1;
    for (int k = 0; k < 9 && i < t.size(); ++k, ++i) {
      if (t[i] < '0' || t[i] > '9') throw std::invalid_argument("bad digit in integer");
      chunk = chunk * 10 + static_cast<uint32_t>(t[i] - '0');
      scale *= 10;
    }
    uint64_t carry = chunk;
    for (auto& limb : r.mag_) {
      carry += static_cast<uint64_t>(limb) * scale;
      limb = static_cast<uint32_t>(carry);
      carry >>= 32;
    }
    if (carry) r.mag_.push_back(static_cast<uint32_t>(carry));
  }
  r.neg_ = neg;
  r.fix();
  return r;
}

size_t BigInt::bits() const {
  if (mag_.empty()) return 0;
  return (mag_.size() - 1) * 32 + static_cast<size_t>(std::bit_width(mag_.back()));
}

bool BigInt::fitsInt64() const {
  if (mag_.size() < 2) return true;
  if (mag_.size() > 2) return false;
  uint64_t u = (static_cast<uint64_t>(mag_[1]) << 32) | mag_[0];
  return u <= static_cast<uint64_t>(INT64_MAX);
}

int64_t BigInt::toInt64() const {
  uint64_t u = 0;
  if (!mag_.empty()) u = mag_[0];
  if (mag_.size() > 1) u |= static_cast<uint64_t>(mag_[1]) << 32;
  auto v = static_cast<int64_t>(u);
  return neg_ ? -v : v;
}

double BigInt::frexp(long& e) const {
  if (mag_.empty()) {
    e = 0;
    return 0;
  }
  size_t b = bits();
  uint64_t top = 0;
  if (b <= 64) {
    for (size_t i = mag_.size(); i-- > 0;) top = (top << 32) | mag_[i];
    top <<= 64 - b;
  } else {
    BigInt s = shiftRight(b - 64);
    top = (static_cast<uint64_t>(s.mag_[1]) << 32) | s.mag_[0];
    // Sticky bit, so that the conversion below rounds correctly.
    if (cmpMag(s.shiftLeft(b - 64).mag_, mag_) != 0) top |= 1;
  }
  e = static_cast<long>(b);
  double m = std::ldexp(static_cast<double>(top), -64);
  return neg_ ? -m : m;
}

std::string BigInt::str() const {
  if (mag_.empty()) return "0";
  Mag m = mag_;
  std::string s;
  while (!m.empty()) {
    uint32_t rem = divSmall(m, 1000000000U);
    for (int k = 0; k < 9 && (rem || !m.empty()); ++k) {
      s.push_back(static_cast<char>('0' + rem % 10));
      rem /= 10;
    }
  }
  if (neg_) s.push_back('-');
  std::reverse(s.begin(), s.end());
  return s;
}

int BigInt::cmpMag(const Mag& a, const Mag& b) {
  if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
  for (size_t i = a.size(); i-- > 0;)
    if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
  return 0;
}

BigInt::Mag BigInt::addMag(const Mag& a, const Mag& b) {
  const Mag& x = a.size() >= b.size() ? a : b;
  const Mag& y = a.size() >= b.size() ? b : a;
  Mag r;
  r.reserve(x.size() + 1);
  uint64_t c = 0;
  for (size_t i = 0; i < x.size(); ++i) {
    c += x[i];
    if (i < y.size()) c += y[i];
    r.push_back(static_cast<uint32_t>(c));
    c >>= 32;
  }
  if (c) r.push_back(static_cast<uint32_t>(c));
  return r;
}

BigInt::Mag BigInt::subMag(const Mag& a, const Mag& b) {
  Mag r(a.size());
  int64_t borrow = 0;
  for (size_t i = 0; i < a.size(); ++i) {
    int64_t d = static_cast<int64_t>(a[i]) - borrow - (i < b.size() ? static_cast<int64_t>(b[i]) : 0);
    borrow = d < 0;
    r[i] = static_cast<uint32_t>(d);
  }
  trim(r);
  return r;
}

BigInt::Mag BigInt::mulMag(const Mag& a, const Mag& b) {
  if (a.empty() || b.empty()) return {};
  if (std::min(a.size(), b.size()) >= 48) return karatsuba(a, b);
  Mag r(a.size() + b.size(), 0);
  for (size_t i = 0; i < a.size(); ++i) {
    uint64_t c = 0;
    uint64_t ai = a[i];
    for (size_t j = 0; j < b.size(); ++j) {
      c += ai * b[j] + r[i + j];
      r[i + j] = static_cast<uint32_t>(c);
      c >>= 32;
    }
    r[i + b.size()] = static_cast<uint32_t>(c);
  }
  trim(r);
  return r;
}

BigInt::Mag BigInt::karatsuba(const Mag& a, const Mag& b) {
  size_t h = std::max(a.size(), b.size()) / 2;
  auto low = [&](const Mag& m) {
    Mag r(m.begin(), m.begin() + static_cast<long>(std::min(h, m.size())));
    trim(r);
    return r;
  };
  auto high = [&](const Mag& m) { return m.size() <= h ? Mag{} : Mag(m.begin() + static_cast<long>(h), m.end()); };
  Mag a0 = low(a), a1 = high(a), b0 = low(b), b1 = high(b);
  Mag z0 = mulMag(a0, b0), z2 = mulMag(a1, b1);
  Mag z1 = subMag(subMag(mulMag(addMag(a0, a1), addMag(b0, b1)), z0), z2);
  Mag r(a.size() + b.size() + 1, 0);
  auto addAt = [&](const Mag& m, size_t at) {
    uint64_t c = 0;
    for (size_t i = 0; i < m.size() || c; ++i) {
      c += r[at + i];
      if (i < m.size()) c += m[i];
      r[at + i] = static_cast<uint32_t>(c);
      c >>= 32;
    }
  };
  addAt(z0, 0);
  addAt(z1, h);
  addAt(z2, 2 * h);
  trim(r);
  return r;
}

uint32_t BigInt::divSmall(Mag& a, uint32_t d) {
  uint64_t rem = 0;
  for (size_t i = a.size(); i-- > 0;) {
    rem = (rem << 32) | a[i];
    a[i] = static_cast<uint32_t>(rem / d);
    rem %= d;
  }
  trim(a);
  return static_cast<uint32_t>(rem);
}

// Knuth, TAOCP volume 2, algorithm D.
void BigInt::divModMag(const Mag& a, const Mag& b, Mag& q, Mag& r) {
  if (cmpMag(a, b) < 0) {
    r = a;
    q.clear();
    return;
  }
  if (b.size() == 1) {
    Mag t = a;
    uint32_t rem = divSmall(t, b[0]);
    q = std::move(t);
    r.clear();
    if (rem) r.push_back(rem);
    return;
  }
  int s = std::countl_zero(b.back());
  size_t n = b.size(), m = a.size() - n;
  Mag v(n), u(a.size() + 1);
  for (size_t i = n; i-- > 0;) {
    uint64_t w = static_cast<uint64_t>(b[i]) << 32 | (i ? b[i - 1] : 0);
    v[i] = static_cast<uint32_t>((w << s) >> 32);
  }
  u[a.size()] = s ? a.back() >> (32 - s) : 0;
  for (size_t i = a.size(); i-- > 0;) {
    uint64_t w = static_cast<uint64_t>(a[i]) << 32 | (i ? a[i - 1] : 0);
    u[i] = static_cast<uint32_t>((w << s) >> 32);
  }
  Mag qq(m + 1, 0);
  for (size_t j = m + 1; j-- > 0;) {
    uint64_t num = static_cast<uint64_t>(u[j + n]) << 32 | u[j + n - 1];
    uint64_t qh = num / v[n - 1], rh = num % v[n - 1];
    while (qh >= (1ULL << 32) || qh * v[n - 2] > ((rh << 32) | u[j + n - 2])) {
      --qh;
      rh += v[n - 1];
      if (rh >= (1ULL << 32)) break;
    }
    int64_t borrow = 0;
    uint64_t carry = 0;
    for (size_t i = 0; i < n; ++i) {
      carry += qh * v[i];
      int64_t t = static_cast<int64_t>(u[i + j]) - borrow - static_cast<int64_t>(carry & 0xffffffffULL);
      u[i + j] = static_cast<uint32_t>(t);
      borrow = t < 0;
      carry >>= 32;
    }
    int64_t t = static_cast<int64_t>(u[j + n]) - borrow - static_cast<int64_t>(carry);
    u[j + n] = static_cast<uint32_t>(t);
    if (t < 0) {
      --qh;
      uint64_t c = 0;
      for (size_t i = 0; i < n; ++i) {
        c += static_cast<uint64_t>(u[i + j]) + v[i];
        u[i + j] = static_cast<uint32_t>(c);
        c >>= 32;
      }
      u[j + n] += static_cast<uint32_t>(c);
    }
    qq[j] = static_cast<uint32_t>(qh);
  }
  Mag rr(n);
  for (size_t i = 0; i < n; ++i) {
    uint64_t w = static_cast<uint64_t>(u[i + 1]) << 32 | u[i];
    rr[i] = static_cast<uint32_t>(w >> s);
  }
  trim(qq);
  trim(rr);
  q = std::move(qq);
  r = std::move(rr);
}

BigInt BigInt::operator-() const {
  BigInt r = *this;
  if (!r.mag_.empty()) r.neg_ = !r.neg_;
  return r;
}

BigInt BigInt::abs() const {
  BigInt r = *this;
  r.neg_ = false;
  return r;
}

BigInt operator+(const BigInt& a, const BigInt& b) {
  BigInt r;
  if (a.neg_ == b.neg_) {
    r.mag_ = BigInt::addMag(a.mag_, b.mag_);
    r.neg_ = a.neg_;
  } else if (BigInt::cmpMag(a.mag_, b.mag_) >= 0) {
    r.mag_ = BigInt::subMag(a.mag_, b.mag_);
    r.neg_ = a.neg_;
  } else {
    r.mag_ = BigInt::subMag(b.mag_, a.mag_);
    r.neg_ = b.neg_;
  }
  r.fix();
  return r;
}

BigInt operator-(const BigInt& a, const BigInt& b) { return a + (-b); }

BigInt operator*(const BigInt& a, const BigInt& b) {
  BigInt r;
  r.mag_ = BigInt::mulMag(a.mag_, b.mag_);
  r.neg_ = a.neg_ != b.neg_;
  r.fix();
  return r;
}

void BigInt::divMod(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r) {
  if (b.isZero()) throw std::domain_error("division by zero");
  BigInt qq, rr;
  divModMag(a.mag_, b.mag_, qq.mag_, rr.mag_);
  qq.neg_ = a.neg_ != b.neg_;
  rr.neg_ = a.neg_;
  qq.fix();
  rr.fix();
  q = std::move(qq);
  r = std::move(rr);
}

BigInt operator/(const BigInt& a, const BigInt& b) {
  BigInt q, r;
  BigInt::divMod(a, b, q, r);
  return q;
}

BigInt operator%(const BigInt& a, const BigInt& b) {
  BigInt q, r;
  BigInt::divMod(a, b, q, r);
  return r;
}

BigInt BigInt::floorDiv(const BigInt& a, const BigInt& b) {
  BigInt q, r;
  divMod(a, b, q, r);
  if (!r.isZero() && r.neg_ != b.neg_) q = q - BigInt(1);
  return q;
}

int BigInt::compare(const BigInt& a, const BigInt& b) {
  if (a.neg_ != b.neg_) return a.neg_ ? -1 : 1;
  int c = cmpMag(a.mag_, b.mag_);
  return a.neg_ ? -c : c;
}

BigInt BigInt::shiftLeft(size_t n) const {
  if (mag_.empty()) return {};
  BigInt r;
  r.neg_ = neg_;
  r.mag_.assign(n / 32, 0);
  unsigned s = n % 32;
  uint32_t carry = 0;
  for (uint32_t limb : mag_) {
    r.mag_.push_back(s ? (limb << s) | carry : limb);
    carry = s ? limb >> (32 - s) : 0;
  }
  if (carry) r.mag_.push_back(carry);
  return r;
}

BigInt BigInt::shiftRight(size_t n) const {
  BigInt r;
  size_t w = n / 32;
  unsigned s = n % 32;
  if (w >= mag_.size()) return r;
  r.neg_ = neg_;
  for (size_t i = w; i < mag_.size(); ++i) {
    uint32_t hi = i + 1 < mag_.size() ? mag_[i + 1] : 0;
    r.mag_.push_back(s ? (mag_[i] >> s) | (hi << (32 - s)) : mag_[i]);
  }
  r.fix();
  return r;
}

// Lehmer's algorithm: most Euclid steps run on the leading 64 bits only.
BigInt BigInt::gcd(BigInt a, BigInt b) {
  a.neg_ = b.neg_ = false;
  if (cmpMag(a.mag_, b.mag_) < 0) std::swap(a, b);
  while (b.mag_.size() > 2) {
    size_t sh = a.bits() - 62;
    BigInt ta = a.shiftRight(sh), tb = b.shiftRight(sh);
    int64_t x = ta.toInt64(), y = tb.toInt64();
    int64_t A = 1, B = 0, C = 0, D = 1;
    while (y + C != 0 && y + D != 0) {
      int64_t q = (x + A) / (y + C);
      if (q != (x + B) / (y + D)) break;
      if (q > INT32_MAX) break;
      int64_t nA = C, nB = D, nC = A - q * C, nD = B - q * D;
      if (std::abs(nC) > INT32_MAX || std::abs(nD) > INT32_MAX) break;
      A = nA; B = nB; C = nC; D = nD;
      int64_t t = x - q * y;
      x = y;
      y = t;
    }
    if (B == 0) {
      BigInt q, r;
      divMod(a, b, q, r);
      a = std::move(b);
      b = std::move(r);
    } else {
      BigInt na = BigInt(A) * a + BigInt(B) * b;
      BigInt nb = BigInt(C) * a + BigInt(D) * b;
      a = std::move(na);
      b = std::move(nb);
      a.neg_ = b.neg_ = false;
      if (cmpMag(a.mag_, b.mag_) < 0) std::swap(a, b);
    }
  }
  if (b.isZero()) return a;
  BigInt q, r;
  divMod(a, b, q, r);
  auto u64 = [](const BigInt& v) {
    uint64_t u = v.mag_.empty() ? 0 : v.mag_[0];
    return v.mag_.size() > 1 ? u | static_cast<uint64_t>(v.mag_[1]) << 32 : u;
  };
  uint64_t x = u64(b), y = u64(r);
  while (y) {
    uint64_t t = x % y;
    x = y;
    y = t;
  }
  return BigInt::fromInt128(static_cast<__int128>(x));
}

BigInt BigInt::pow10(unsigned n) {
  BigInt r(1), base(10);
  while (n) {
    if (n & 1U) r = r * base;
    n >>= 1;
    if (n) base = base * base;
  }
  return r;
}

BigInt BigInt::isqrt(const BigInt& a) {
  if (a.isZero()) return a;
  BigInt x = BigInt(1).shiftLeft((a.bits() + 1) / 2);
  for (;;) {
    BigInt y = (x + a / x).shiftRight(1);
    if (!(y < x)) return x;
    x = std::move(y);
  }
}

}  // namespace fg
