#ifdef MOOSE_MFEM_ENABLED

#include "MFEMScalarLawFunctionBase.h"
#include "MFEMScalarLawCoefficient.h"

InputParameters
MFEMScalarLawFunctionBase::validParams()
{
  InputParameters params = Function::validParams();
  params.addRequiredParam<MFEMScalarCoefficientName>(
      "argument",
      "Scalar coefficient s the law is evaluated at by host consumers, e.g. "
      "'<variable>_curl_mag'.");
  return params;
}

MFEMScalarLawFunctionBase::MFEMScalarLawFunctionBase(const InputParameters & parameters)
  : Function(parameters),
    _mfem_problem(
        cast_ref<MFEMProblem &>(*parameters.getCheckedPointerParam<SubProblem *>("_subproblem"))),
    _argument_name(getParam<MFEMScalarCoefficientName>("argument"))
{
  auto & coefficients = _mfem_problem.getCoefficients();
  coefficients.declareScalar<MFEMScalarLawCoefficient>(
      name(), *this, MFEMScalarLawCoefficient::Quantity::K);
  coefficients.declareScalar<MFEMScalarLawCoefficient>(
      name() + "_s_dk_ds", *this, MFEMScalarLawCoefficient::Quantity::S_DK_DS);
}

void
MFEMScalarLawFunctionBase::initialSetup()
{
  // Variable coefficients such as '<variable>_curl_mag' may be declared after this object
  auto & coefficients = _mfem_problem.getCoefficients();
  auto & argument = coefficients.getScalarCoefficient(_argument_name);
  for (const auto & coef_name : {name(), name() + "_s_dk_ds"})
    cast_ref<MFEMScalarLawCoefficient &>(coefficients.getScalarCoefficient(coef_name))
        .SetArgument(argument);
}

#endif