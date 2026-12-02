#ifdef MOOSE_MFEM_ENABLED

#include "MFEMHermiteTableLawFunction.h"
#include "DelimitedFileReader.h"

#include "libmesh/utility.h"

registerMooseObject("MooseApp", MFEMHermiteTableLawFunction);

namespace
{
/**
 * Whether the cubic Hermite interpolant on a segment is nondecreasing, given its end slopes as
 * multiples alpha and beta of the segment's secant slope. This is the necessary and sufficient
 * condition of Fritsch and Carlson, SIAM J. Numer. Anal. 17(2), 238-246 (1980), Lemma 2.
 */
bool
hermiteMonotone(const Real alpha, const Real beta)
{
  if (alpha < 0 || beta < 0)
    return false;
  if (alpha + beta - 2 <= 0 || 2 * alpha + beta - 3 <= 0 || alpha + 2 * beta - 3 <= 0)
    return true;
  return alpha - Utility::pow<2>(2 * alpha + beta - 3) / (3 * (alpha + beta - 2)) >= 0;
}
}

InputParameters
MFEMHermiteTableLawFunction::validParams()
{
  InputParameters params = MFEMScalarLawFunctionBase::validParams();
  params.addClassDescription(
      "Scalar law $k(s) = y(s)/s$, evaluable in MFEM device kernels, where $y(s) = s k(s)$ is the "
      "cubic Hermite interpolant of tabulated knots, continued linearly beyond the last one.");
  params.addRequiredParam<FileName>(
      "data_file",
      "File with three columns: the knots $s_i$, strictly increasing from 0; the values $y_i$, "
      "starting from 0; and the slopes $dy/ds$ at the knots. A first row of column names and "
      "rows starting with '#' are skipped.");
  return params;
}

MFEMHermiteTableLawFunction::MFEMHermiteTableLawFunction(const InputParameters & parameters)
  : MFEMScalarLawFunctionBase(parameters)
{
  MooseUtils::DelimitedFileReader reader(getParam<FileName>("data_file"), &comm());
  reader.setComment("#");
  reader.read();
  const auto & columns = reader.getData();
  if (columns.size() != 3)
    paramError("data_file", "must have three columns, s, y and dy/ds, not ", columns.size());
  const auto & s = columns[0];
  const auto & y = columns[1];
  const auto & dy_ds = columns[2];
  if (s.size() < 2)
    paramError("data_file", "must have at least two knots");
  // y(0) = 0 makes k = y / s finite at s = 0, where it takes the value dy/ds(0)
  if (s[0] != 0 || y[0] != 0)
    paramError("data_file", "must start from s = 0, y = 0, so that k = y/s is finite at s = 0");
  // y strictly increasing for all s >= 0 keeps the nonlinear curl-curl problem well posed, as the
  // range checks of MFEMPowerLawFunction do for that law. On a segment with a positive rise, a
  // nondecreasing cubic is strictly increasing, since its derivative can only vanish at points.
  if (!(dy_ds.back() > 0))
    paramError("data_file",
               "must end with a positive slope, which continues y beyond the last knot");

  const auto n = s.size() - 1;
  _knots.SetSize(n + 1);
  _coeffs.SetSize(4 * n);
  for (const auto i : index_range(s))
    _knots[i] = s[i];
  for (const auto i : make_range(n))
  {
    const Real width = s[i + 1] - s[i];
    const Real rise = y[i + 1] - y[i];
    if (!(width > 0))
      paramError("data_file",
                 "knots must be strictly increasing, but s = ",
                 s[i + 1],
                 " follows s = ",
                 s[i]);
    const Real secant = rise / width;
    if (!(rise > 0) || !hermiteMonotone(dy_ds[i] / secant, dy_ds[i + 1] / secant))
      paramError("data_file",
                 "y is not strictly increasing between s = ",
                 s[i],
                 " and s = ",
                 s[i + 1],
                 ", which leaves the nonlinear problem ill posed");
    _coeffs[4 * i] = y[i];
    _coeffs[4 * i + 1] = dy_ds[i];
    _coeffs[4 * i + 2] = (3 * secant - 2 * dy_ds[i] - dy_ds[i + 1]) / width;
    _coeffs[4 * i + 3] = (dy_ds[i] + dy_ds[i + 1] - 2 * secant) / (width * width);
  }
  _y_end = y.back();
  _dy_end = dy_ds.back();
}

MFEMHermiteTableLawFunction::Law
MFEMHermiteTableLawFunction::getLaw(const bool on_device) const
{
  return Moose::MFEM::HermiteTableLaw{static_cast<int>(_knots.Size()) - 1,
                                      _knots.Read(on_device),
                                      _coeffs.Read(on_device),
                                      _y_end,
                                      _dy_end};
}

#endif