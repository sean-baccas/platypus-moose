// no ifdef moose enabled here, since we need this to
// be compiled in .cxx file

#pragma once

#include "libmesh/ignore_warnings.h"
#include "mfem.hpp"
#include "libmesh/restore_warnings.h"

namespace Moose::MFEM
{
/**
 * k(s) = a + b s^n. Plain data, copied by value into device kernels.
 */
struct PowerLaw
{
  mfem::real_t a;
  mfem::real_t b;
  mfem::real_t n;

  /// Evaluate k(s) and s dk/ds
  MFEM_HOST_DEVICE inline void
  eval(const mfem::real_t s, mfem::real_t & k, mfem::real_t & s_dk_ds) const;
};

// We are writing it this way to avoid virtual functions in device code.
MFEM_HOST_DEVICE inline void
PowerLaw::eval(const mfem::real_t s, mfem::real_t & k, mfem::real_t & s_dk_ds) const
{
  // pow(0, 0) == 1, so n = 0 gives the constant a + b
  const mfem::real_t b_sn = b * pow(s, n);
  k = a + b_sn;
  s_dk_ds = n * b_sn;
}

/**
 * k(s) = y(s) / s, where y(s) = s k(s) is the cubic Hermite interpolant of tabulated knots
 * (s_i, y_i, dy/ds_i), continued linearly with its last slope beyond the last knot. Tabulating y
 * rather than k suits constitutive curves measured as H(B) or E(J). The knots start from
 * s_0 = y_0 = 0, which keeps k finite as s -> 0. Plain data, copied by value into device kernels;
 * the arrays belong to the MOOSE object that builds the law.
 */
struct HermiteTableLaw
{
  /// Number of segments
  int n;
  /// The n + 1 knots s_i, strictly increasing from s_0 = 0
  const mfem::real_t * knots;
  /// y = c0 + t (c1 + t (c2 + t c3)) on segment i, with t = s - s_i and c0..c3 at coeffs[4 i]
  const mfem::real_t * coeffs;
  /// y at the last knot
  mfem::real_t y_end;
  /// dy/ds at the last knot, the slope of y beyond it
  mfem::real_t dy_end;

  /// Evaluate k(s) and s dk/ds
  MFEM_HOST_DEVICE inline void
  eval(const mfem::real_t s, mfem::real_t & k, mfem::real_t & s_dk_ds) const;
};

MFEM_HOST_DEVICE inline void
HermiteTableLaw::eval(const mfem::real_t s, mfem::real_t & k, mfem::real_t & s_dk_ds) const
{
  // k = y / s and s dk/ds = dy/ds - y / s
  if (s >= knots[n])
  {
    k = (y_end + dy_end * (s - knots[n])) / s;
    s_dk_ds = dy_end - k;
    return;
  }

  // Binary search for the segment i with knots[i] <= s < knots[i + 1]. The trip count depends
  // only on n, so the threads of a warp stay in step.
  int i = 0;
  for (int len = n; len > 1;)
  {
    const int half = len / 2;
    i = s >= knots[i + half] ? i + half : i;
    len -= half;
  }

  const mfem::real_t * const c = coeffs + 4 * i;
  const mfem::real_t t = s - knots[i];
  if (i == 0)
  {
    // c0 = y_0 = 0 and t = s here, so y / s divides exactly and stays finite at s = 0
    k = c[1] + t * (c[2] + t * c[3]);
    s_dk_ds = t * (c[2] + 2 * t * c[3]);
    return;
  }
  const mfem::real_t y = c[0] + t * (c[1] + t * (c[2] + t * c[3]));
  const mfem::real_t dy_ds = c[1] + t * (2 * c[2] + 3 * t * c[3]);
  k = y / s;
  s_dk_ds = dy_ds - k;
}

/**
 * One of the laws above, tagged with which. A tagged union rather than std::variant, since
 * std::visit is not available in device code. Converts implicitly from each law, so a law
 * function can return its own law type.
 */
struct Law
{
  enum class Kind
  {
    POWER,
    HERMITE_TABLE
  };

  Law(const PowerLaw & law) : kind(Kind::POWER), power(law) {}
  Law(const HermiteTableLaw & law) : kind(Kind::HERMITE_TABLE), hermite_table(law) {}

  /// Evaluate k(s) and s dk/ds with the law held
  MFEM_HOST_DEVICE inline void
  eval(const mfem::real_t s, mfem::real_t & k, mfem::real_t & s_dk_ds) const;

  Kind kind;
  union
  {
    PowerLaw power;
    HermiteTableLaw hermite_table;
  };
};

MFEM_HOST_DEVICE inline void
Law::eval(const mfem::real_t s, mfem::real_t & k, mfem::real_t & s_dk_ds) const
{
  if (kind == Kind::POWER)
    power.eval(s, k, s_dk_ds);
  else
    hermite_table.eval(s, k, s_dk_ds);
}

} // namespace Moose::MFEM
