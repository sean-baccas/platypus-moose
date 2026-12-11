//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "libmesh/ignore_warnings.h"
#include "mfem.hpp"
#include "libmesh/restore_warnings.h"
#include "MooseError.h"
#include "MooseError.h"
#include "PerfGraphRegistry.h"
#include "PerfGuard.h"
#include <optional>

namespace Moose::MFEM
{

// Sum of the nonlinear form's gradient (A) and the assembled linear operator (B), with
// PerfGraph timing on Mult. A must be the ConstrainedOperator from ParNonlinearForm::GetGradient
// with DIAG_ZERO, and B must use DIAG_ONE, so that the essential rows of the summed diagonal are 1.
class JacobianSumOperator : public mfem::Operator
{
public:
  JacobianSumOperator(const mfem::Operator * A, const mfem::Operator * B, PerfGraph * perf_graph)
    : Operator(A->Height(), A->Width()), _A(A), _B(B), _z(A->Height()), _perf_graph(perf_graph)
  {
    mooseAssert(A->Width() == B->Width(), "Operator Widths must match");
    mooseAssert(A->Height() == B->Height(), "Operator Heights must match");

    // skipping check for if A or B casts into a mfem::Solver. They should
    // not be in iterative mode.
  }

  ~JacobianSumOperator() override = default;

  void Mult(const mfem::Vector & x, mfem::Vector & y) const override
  {
    static const PerfID perf_id =
        moose::internal::getPerfGraphRegistry().registerSection("JacobianSumOperator::Mult", 3);
    std::optional<PerfGuard> guard;
    if (_perf_graph)
      guard.emplace(*_perf_graph, perf_id);

    _z.SetSize(_A->Height());
    _A->Mult(x, _z);
    _B->Mult(x, y);
    add(_z, y, y);
    // Kernel launches are asynchronous; wait for them so their time lands in this section
    MFEM_DEVICE_SYNC;
  }

  void MultTranspose(const mfem::Vector & x, mfem::Vector & y) const override
  {
    _z.SetSize(_A->Width());
    _A->MultTranspose(x, _z);
    _B->MultTranspose(x, y);
    add(_z, y, y);
  }

  // The diagonal of the nonlinear form's gradient comes from _A->AssembleDiagonal(). _A is
  // the ConstrainedOperator return by ParNonlinearForm::GetGradient(). The call computes:
  //   - AssembleGradDiagonalPA on each domain integrator, keeping only the elements in that
  //     integrator's block markers
  //   - the unsigned element-restriction transpose |R|^T, so the orientation signs on shared
  //     H(curl)/H(div) DoFs are squared rather than cancelling;
  //   - P^T onto true DoFs
  //   - zeros on the essential rows (FormJacobianOperator sets DIAG_ZERO)
  //
  // An earlier version reimplemented this by hand (AssembleDiagonalOnNonlinearForm) for two
  // reasons:
  //   - MFEM used the signed R^T, which gave wrong diagonals for ND/RT spaces. This was fixed
  //     in mfem@fafa993ad0 ("Update PANonlinearFormExtension::Gradient::AssembleDiagonal to
  //     support discarding DoF orientations").
  //   - PANonlinearFormExtension ignored the markers passed to AddDomainIntegrator. This was
  //     fixed by "Support element markers in PA nonlinear forms" (mfem#5825).
  //
  // Both fixes are required and this branch won't work without them.
  void AssembleDiagonal(mfem::Vector & diag) const override
  {
    _z.SetSize(diag.Size());
    _A->AssembleDiagonal(_z);   // masked, |Rᵀ|, Pᵀ, essential rows zeroed (DIAG_ZERO)
    _B->AssembleDiagonal(diag); // essential rows = 1 (DIAG_ONE)
    diag += _z;
  }

private:
  const mfem::Operator *_A, *_B;
  mutable mfem::Vector _z;
  PerfGraph * const _perf_graph;
};

} // namespace Moose::MFEM
