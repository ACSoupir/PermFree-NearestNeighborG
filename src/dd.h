#ifndef PERMFREEG_DD_HPP
#define PERMFREEG_DD_HPP

#include <cmath>

// Minimal double-double arithmetic (Dekker/Knuth algorithms, FMA based).
//
// A DD number is the unevaluated sum hi + lo of two doubles, carrying about 32
// significant decimal digits.  It is used to accumulate the exact analytic
// moments so that the final answer is rounded to double once, instead of
// accumulating the O(10^6)-term pair sums in plain double (which loses 7-16
// digits to cancellation where the variance is small).

namespace permfreeG {

struct DD {
  double hi;
  double lo;

  DD() : hi(0.0), lo(0.0) {}
  DD(double h) : hi(h), lo(0.0) {}
  DD(double h, double l) : hi(h), lo(l) {}

  // Upper word; for a normalised DD this is the correctly rounded value.
  double value() const { return hi; }
};

inline DD two_sum(double a, double b) {
  const double s = a + b;
  const double bb = s - a;
  return DD(s, (a - (s - bb)) + (b - bb));
}

inline DD fast_two_sum(double a, double b) {  // requires |a| >= |b|
  const double s = a + b;
  return DD(s, b - (s - a));
}

inline DD two_prod(double a, double b) {
  const double p = a * b;
  return DD(p, std::fma(a, b, -p));
}

inline DD operator+(DD a, DD b) {
  const DD s = two_sum(a.hi, b.hi);
  const double lo = s.lo + a.lo + b.lo;
  return fast_two_sum(s.hi, lo);
}

inline DD operator-(DD a, DD b) { return a + DD(-b.hi, -b.lo); }

inline DD operator-(DD a) { return DD(-a.hi, -a.lo); }

inline DD operator*(DD a, DD b) {
  const DD p = two_prod(a.hi, b.hi);
  const double lo = p.lo + a.hi * b.lo + a.lo * b.hi;
  return fast_two_sum(p.hi, lo);
}

inline DD operator*(DD a, double b) {
  const DD p = two_prod(a.hi, b);
  const double lo = p.lo + a.lo * b;
  return fast_two_sum(p.hi, lo);
}

inline DD operator*(double a, DD b) { return b * a; }

inline DD operator/(DD a, DD b) {
  const double q1 = a.hi / b.hi;
  DD q(q1);
  DD r = a - q * b;
  const double q2 = r.hi / b.hi;
  q = q + DD(q2);
  r = r - DD(q2) * b;
  const double q3 = r.hi / b.hi;
  return q + DD(q3);
}

}  // namespace permfreeG

#endif  // PERMFREEG_DD_HPP
