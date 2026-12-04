//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#pragma once
#include "MFEMVectorMagnitudeCoefficient.h"
#include "MooseError.h"

class MFEMScalarLawCoefficient;

namespace Moose::MFEM
{
/**
 * Matrix coefficient for the Jacobian of NLCurlCurlIntegrator.
 *
 * Produces the matrix
 *   k(|curl u|) I + |curl u| dk/d|curl u| (curl u_hat \otimes curl u_hat)
 */
class NLCurlCurlJacMatrixCoefficient : public mfem::SymmetricMatrixCoefficient
{
public:
  NLCurlCurlJacMatrixCoefficient(mfem::Coefficient & k,
                                 mfem::Coefficient & curlu_dk_dcurlu,
                                 mfem::VectorCoefficient & curlu_vec,
                                 mfem::real_t curlu_zero_tol);

  using mfem::SymmetricMatrixCoefficient::Eval;
  void Eval(mfem::DenseSymmetricMatrix & K,
            mfem::ElementTransformation & T,
            const mfem::IntegrationPoint & ip) override;
  void SetTime(mfem::real_t t) override;

protected:
  mfem::Coefficient & _k_coef;
  mfem::Coefficient & _curlu_dk_dcurlu_coef;
  const mfem::real_t _curlu_zero_tol;
  mfem::NormalizedVectorCoefficient _curlu_hat_coef;
};

/**
 * \f[
 * (k(|\vec \nabla \times \vec u|) \vec \nabla \times \vec u, \vec \nabla \times \vec v)
 * \f]
 */
class NLCurlCurlIntegrator : public mfem::NonlinearFormIntegrator
{
public:
  NLCurlCurlIntegrator(mfem::Coefficient & k,
                       mfem::Coefficient & curlu_dk_dcurlu,
                       mfem::VectorCoefficient & curlu_vec,
                       mfem::real_t curlu_zero_tol = 1e-32,
                       const mfem::IntegrationRule * ir = nullptr,
                       const mfem::Array<int> * subdomain_markers = nullptr);

  virtual void AssembleElementVector(const mfem::FiniteElement & el,
                                     mfem::ElementTransformation & Tr,
                                     const mfem::Vector & elfun,
                                     mfem::Vector & elvect) override;
  virtual void AssembleElementGrad(const mfem::FiniteElement & el,
                                   mfem::ElementTransformation & Tr,
                                   const mfem::Vector & elfun,
                                   mfem::DenseMatrix & elmat) override;

  using mfem::NonlinearFormIntegrator::AssemblePA;
  void AssemblePA(const mfem::FiniteElementSpace & fes) override;
  void AssembleGradPA(const mfem::Vector & x, const mfem::FiniteElementSpace & fes) override;
  void AddMultPA(const mfem::Vector & x, mfem::Vector & y) const override;
  void AddMultGradPA(const mfem::Vector & x, mfem::Vector & y) const override;
  void AssembleGradDiagonalPA(mfem::Vector & diag) const override;

  /// Performs the setup for both AssemblePA and AssembleGradPA, then returns
  /// the integration rule we need for projecting coefficients. This also
  /// ensures that _qspace_ir is set correctly.
  void PreAssemblySetup(const mfem::FiniteElementSpace & fes);

  // Evaluates the physical curl of the state E-vector x at the quadpoints into _curl_qp
  void ComputeCurlAtQuadPoints(const mfem::Vector & x) const;

  /// Evaluates k at the state E-vector x on the points of the law coefficient's k target
  void ComputeKAtTarget(const mfem::Vector & x, const mfem::FiniteElementSpace & fes);

protected:
  /// Zeroes the partial assembly data of the elements outside the blocks of the integrator
  void zeroUnmarkedElements(mfem::Vector & pa_data) const;

  mfem::CurlCurlIntegrator _curlcurl_res_integ; // (k(|curl u|) curl u, curl phi_j)
  NLCurlCurlJacMatrixCoefficient _curlcurl_jac_matrix_coef;
  mfem::CurlCurlIntegrator _curlcurl_jac_integ;

  // Extra stuff we need for the PA extension
  mfem::Vector _pa_grad_data;

  // make the res data mutable, so we can construct it on-the-fly with the current solution
  // as an E-vector during AddMultPA
  mutable mfem::Vector _pa_res_data;

  // Similarly, we introduce mutable vectors for the curl of the current state (evaluated on
  // quadpoints) and ditto for the current k(s) evaluated on quadpoints
  mutable mfem::Vector _curl_qp;

  /// Physical curl at the points of the law coefficient's k target, laid out as (3, NQ, NE)
  mfem::Vector _k_target_curl;

  const mfem::DofToQuad * _mapsO;       ///< Not owned. DOF-to-quad map, open.
  const mfem::DofToQuad * _mapsC;       ///< Not owned. DOF-to-quad map, closed.
  const mfem::GeometricFactors * _geom; ///< Not owned
  int _dim, _ne, _nq, _dofs1D, _quad1D;

  /// Since k() is a scalar function, the matrices we form will always be symmetric,
  /// since the two matrices we form are k(s) J^TJ and k'(s)/s * J^T * (curl u) * (curl u)^T J,
  /// both of which are symmetric.
  const bool _symmetric = true; ///< False if using a nonsymmetric matrix coefficient
  /// Number of matrix elements to store per quadpoint. Since we only support 3D matrices
  /// with scalar k, we can set this to 6 (the no. of distinct entries for a 3x3 symmetric matrix)
  const int _ndata = 6;

  /// Coefficient for k(s)
  mfem::Coefficient & _k_coef;
  /// Coefficient for s*k'(s), with s = |curl u|
  mfem::Coefficient & _curlu_dk_dcurlu_coef;
  /// Coefficient for the curl of u
  mfem::VectorCoefficient & _curlu_coef;

  /// Tolerance for zero-ing out 1.0 / |curl u| when forming jacobian operator
  mfem::real_t _curlu_zero_tol;

  /// Quadrature space the solution-dependent coefficients are projected onto. Owned, and
  /// rebuilt whenever the mesh or integration rule it was built from changes.
  std::unique_ptr<mfem::QuadratureSpace> _qspace;
  /// What _qspace was built from, used to detect that it has gone stale. The sequence counter
  /// catches in-place refinement, which leaves the mesh pointer unchanged.
  const mfem::Mesh * _qspace_mesh = nullptr;
  long _qspace_mesh_sequence = -1;
  const mfem::IntegrationRule * _qspace_ir = nullptr;

  // If this pointer is non-null, then we can evaluate k(s) and sk'(s) on the device. We init
  // this one in the constructor with a dynamic cast from the k coefficient. It has an eval()
  // method that handles both the k and the sk'(s)
  const MFEMScalarLawCoefficient * const _law_coef;

  /// Markers of the blocks the integrator is restricted to, indexed by attribute - 1, or nullptr
  /// for every block. mfem's partial assembly of nonlinear forms ignores the markers a form is
  /// given, so under partial assembly the integrator applies them itself. Not owned.
  const mfem::Array<int> * const _subdomain_markers;
  /// 1 for each element in the blocks of _subdomain_markers, 0 otherwise; built with _qspace
  mfem::Array<int> _elem_marked;
};
}

#endif
