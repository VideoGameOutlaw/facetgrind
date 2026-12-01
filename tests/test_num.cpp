// Big integers and rationals against identities, 128-bit arithmetic and known values.
#include <cmath>
#include <cstdint>
#include <random>

#include "check.hpp"
#include "num/rational.hpp"

using namespace fg;

static std::mt19937_64 rng(7);

static BigInt randomBig(int limbs) {
  BigInt r;
  for (int i = 0; i < limbs; ++i) {
    uint64_t v = rng();
    if (rng() % 5 == 0) v = rng() % 2 ? 0 : ~0ULL;  // long runs of equal bits stress carries
    r = r.shiftLeft(32) + BigInt(static_cast<long long>(v & 0xffffffffULL));
  }
  return rng() % 2 ? r : -r;
}

int main() {
  CHECK(BigInt::parse("-00012").str() == "-12");
  CHECK(BigInt::parse("123456789012345678901234567890").str() == "123456789012345678901234567890");
  CHECK_THROWS(BigInt::parse(""));
  CHECK_THROWS(BigInt::parse("12x"));
  CHECK((BigInt::pow10(40) - BigInt(1)).str() == std::string(40, '9'));
  CHECK(BigInt(INT64_MIN).str() == "-9223372036854775808");
  for (int i = 0; i < 20000; ++i) {
    auto small = [&] { return static_cast<long long>(rng() >> (rng() % 63)) * (rng() % 2 ? 1 : -1) / 2; };
    long long a = small(), b = small();
    __int128 p = static_cast<__int128>(a) * b;
    CHECK(BigInt(a) * BigInt(b) == BigInt::fromInt128(p));
    CHECK(BigInt(a) + BigInt(b) == BigInt::fromInt128(static_cast<__int128>(a) + b));
    if (b) {
      CHECK((BigInt(a) / BigInt(b)).toInt64() == a / b);
      CHECK((BigInt(a) % BigInt(b)).toInt64() == a % b);
    }
  }
  for (int i = 0; i < 4000; ++i) {
    BigInt a = randomBig(1 + static_cast<int>(rng() % 40)), b = randomBig(1 + static_cast<int>(rng() % 25));
    BigInt c = randomBig(1 + static_cast<int>(rng() % 12));
    CHECK((a + b) - b == a);
    CHECK((a + b) * c == a * c + b * c);
    CHECK(BigInt::parse(a.str()) == a);
    if (!b.isZero()) {
      BigInt q, r;
      BigInt::divMod(a, b, q, r);
      CHECK(q * b + r == a);
      CHECK(BigInt::compare(r.abs(), b.abs()) < 0);
      CHECK(r.isZero() || r.negative() == a.negative());
      BigInt f = BigInt::floorDiv(a, b);
      BigInt rest = a - f * b;
      CHECK(rest.isZero() || rest.negative() == b.negative());
    }
    if (!a.isZero() && !b.isZero() && !c.isZero()) {
      BigInt g = BigInt::gcd(a * c, b * c);
      CHECK((g % c).isZero());
      CHECK((a * c % g).isZero() && (b * c % g).isZero());
      CHECK(BigInt::gcd(a * c / g, b * c / g).isOne());
    }
    BigInt s = BigInt::isqrt(a.abs());
    CHECK(!(a.abs() < s * s));
    CHECK(a.abs() < (s + BigInt(1)) * (s + BigInt(1)));
    size_t k = rng() % 100;
    CHECK(a.shiftLeft(k).shiftRight(k) == a);
  }
  // Products large enough for Karatsuba, against the schoolbook identity (x+1)(x-1) = x^2 - 1.
  for (int i = 0; i < 50; ++i) {
    BigInt x = randomBig(150 + static_cast<int>(rng() % 100));
    CHECK((x + BigInt(1)) * (x - BigInt(1)) == x * x - BigInt(1));
  }

  CHECK(Rational::parse("0.1") + Rational::parse("0.2") == Rational::parse("3e-1"));
  CHECK(Rational::parse("-2.50E+2").str() == "-250");
  CHECK(Rational::parse("6/-4").str() == "-3/2");
  CHECK(Rational::parse(".5").str() == "1/2");
  for (const char* bad : {"", "-", "1.2.3", "1e", "e5", "1/0", "0x10", "1e99999"}) CHECK_THROWS(Rational::parse(bad));
  CHECK(Rational::ratio(-7, 2).floor() == Rational(-4));
  CHECK(Rational::ratio(-7, 2).ceil() == Rational(-3));
  // Numerator and denominator together exceed 63 bits.
  CHECK(Rational::ratio(-INT64_MAX, INT64_MAX - 1).floor() == Rational(-2));
  CHECK(Rational::ratio(INT64_MAX, INT64_MAX - 1).ceil() == Rational(2));
  CHECK(Rational::ratio(1 - INT64_MAX, INT64_MAX).floor() == Rational(-1));
  CHECK_THROWS(Rational(1) / Rational(0));
  Rational h;
  for (int i = 1; i <= 60; ++i) h += Rational::ratio(1, i);
  CHECK(h.str() == "15117092380124150817026911/3230237388259077233637600");
  for (int i = 0; i < 20000; ++i) {
    auto r = [&] {
      auto n = static_cast<long long>(rng() >> (rng() % 60)) / 2;
      return Rational::ratio(n, static_cast<long long>(rng() >> (2 + rng() % 58)) + 1);
    };
    Rational a = r(), b = r(), c = r();
    CHECK((a + b) + c == a + (b + c));
    CHECK(a * (b + c) == a * b + a * c);
    CHECK((a - b) + b == a);
    if (!b.isZero()) CHECK(a / b * b == a);
    CHECK((a < b) == ((b - a).sign() > 0));
    CHECK(a.floor() <= a && a < a.floor() + Rational(1));
    CHECK(Rational::parse(a.str()) == a);
  }
  for (int i = 0; i < 20000; ++i) {
    union {
      uint64_t u;
      double d;
    } v;
    v.u = rng();
    if (!std::isfinite(v.d) || std::fabs(v.d) < 1e-290 || std::fabs(v.d) > 1e290) continue;
    CHECK(Rational::fromDouble(v.d).toDouble() == v.d);
    double n = static_cast<double>(rng() >> 11), m = static_cast<double>((rng() >> 11) + 1);
    CHECK((Rational::fromDouble(n) / Rational::fromDouble(m)).toDouble() == n / m);  // correct rounding
  }
  {  // just above a tie: the digits beyond the double decide the rounding
    BigInt one = BigInt(1).shiftLeft(200), half = BigInt(1).shiftLeft(147);
    CHECK(Rational(one + half + BigInt(1), one).toDouble() == 1 + 0x1p-52);
    CHECK(Rational(one + half, one).toDouble() == 1);
    CHECK(Rational(one + half + half + half - BigInt(1), one).toDouble() == 1 + 0x1p-52);
  }
  CHECK(Rational::approximate(0.333333333333, 100).str() == "1/3");
  CHECK(Rational::approximate(-2.75, 1000).str() == "-11/4");
  CHECK(Rational::approximate(3.14159265358979, 200).str() == "22/7" || Rational::approximate(3.14159265358979, 200).str() == "355/113");
  return testing::report("num");
}
