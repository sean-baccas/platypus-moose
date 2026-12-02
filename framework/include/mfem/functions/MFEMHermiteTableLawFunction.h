#ifdef MOOSE_MFEM_ENABLED

#pragma once

#include "MFEMScalarLawFunctionBase.h"

/**
 * Scalar law k(s) = y(s) / s, with y(s) = s k(s) the cubic Hermite interpolant of knots read from
 * a file, continued linearly with its last slope beyond the last knot.
 */
class MFEMHermiteTableLawFunction : public MFEMScalarLawFunctionBase
{
public:
  static InputParameters validParams();

  MFEMHermiteTableLawFunction(const InputParameters & parameters);

  Law getLaw(bool on_device) const override;

private:
  /// The knots s_i
  mfem::Vector _knots;
  /// Four polynomial coefficients of y per segment, laid out as Moose::MFEM::HermiteTableLaw reads
  /// them
  mfem::Vector _coeffs;
  /// y at the last knot
  mfem::real_t _y_end;
  /// dy/ds at the last knot
  mfem::real_t _dy_end;
};

#endif