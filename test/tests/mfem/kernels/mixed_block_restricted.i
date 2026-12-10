# Checks that a block-restricted mixed bilinear form acts only on its blocks.
#
# Solves the L2 projection of a source restricted to block 1,
#
#   (u, v) = (f, v)_{block 1}  for all v in V,
#
# where u and f are both in the same H(curl) space V, and f is a uniform field
# (1, 0, 0), which V represents exactly. The source term comes from a mixed
# bilinear form whose trial variable f is eliminated onto the right-hand side.
# Since f is itself in V, taking v = f gives
#
#   (u, f)_Omega = (f, f)_{block 1} = |block 1| = 1,
#
# whatever the mesh resolution. The mesh is three unit cubes with block 1 in the
# middle, and the elements of block 2 share edges with block 1, so f is nonzero in
# both blocks. A mixed form that ignored its block restriction would integrate over
# the whole domain instead and give (u, f)_Omega = |Omega| = 3.

[Mesh]
  type = MFEMFileMesh
  file = ../mesh/three_cubes.mesh
  uniform_refine = 2
[]

[Problem]
  type = MFEMProblem
[]

[FESpaces]
  [HCurlFESpace]
    type = MFEMVectorFESpace
    fec_type = ND
    fec_order = FIRST
  []
[]

[Variables]
  [u]
    type = MFEMVariable
    fespace = HCurlFESpace
  []
[]

[AuxVariables]
  [f]
    type = MFEMVariable
    fespace = HCurlFESpace
  []
[]

[Functions]
  [uniform_field]
    type = ParsedVectorFunction
    expression_x = 1
    expression_y = 0
    expression_z = 0
  []
[]

[ICs]
  [f_ic]
    type = MFEMVectorIC
    variable = f
    vector_coefficient = uniform_field
  []
[]

[Kernels]
  [mass]
    type = MFEMVectorFEMassKernel
    variable = u
  []
  [source]
    type = MFEMMixedVectorMassKernel
    variable = u
    trial_variable = f
    # Eliminated trial variables are moved to the right-hand side with a factor of -1
    coefficient = -1
    block = 1
  []
[]

[Solvers]
  [jacobi]
    type = MFEMOperatorJacobiSmoother
  []
  [cg]
    type = MFEMCGSolver
    preconditioner = jacobi
    l_tol = 1e-12
    l_max_its = 1000
    print_level = 0
  []
[]

[Executioner]
  type = MFEMSteady
  device = cpu
[]

[Postprocessors]
  # (u, f) over the whole domain: 1 if the source is restricted to block 1, 3 if not
  [projection_integral]
    type = MFEMVectorFEInnerProductIntegralPostprocessor
    primal_variable = u
    dual_variable = f
  []
  # (f, f) over block 1, the value projection_integral should take
  [source_block_integral]
    type = MFEMVectorFEInnerProductIntegralPostprocessor
    primal_variable = f
    dual_variable = f
    block = 1
  []
[]

[Outputs]
  [csv]
    type = CSV
    file_base = OutputData/MixedBlockRestricted
  []
[]
