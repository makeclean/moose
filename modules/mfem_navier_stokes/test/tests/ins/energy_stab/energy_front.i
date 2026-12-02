# Transient advection of a sharp temperature front in 1D. The velocity block is a mass matrix only,
# so the prescribed uniform velocity is preserved and the temperature equation sees a constant
# u = 1. Without SUPG the P1 discretization of the front is under-resolved at Pe_h = infinity.

[Mesh]
  [gen]
    type = MFEMGeneratedMeshGenerator
    dim = 1
    nx = 100
    xmax = 1.0
  []
[]

[Problem]
  type = MFEMProblem
[]

[FESpaces]
  [vel_fe]
    type = MFEMVectorFESpace
    fec_type = H1
    fec_order = FIRST
  []
  [T_fe]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = FIRST
  []
[]

[Variables]
  [velocity]
    type = MFEMVariable
    fespace = vel_fe
  []
  [temperature]
    type = MFEMVariable
    fespace = T_fe
  []
[]

[Functions]
  [inflow]
    type = ParsedVectorFunction
    expression_x = '1.0'
  []
  [front]
    type = MFEMParsedFunction
    expression = '0.5 * (1.0 - tanh((x - 0.3 - t) / 0.01))'
  []
[]

[ICs]
  [velocity_ic]
    type = MFEMVectorIC
    variable = velocity
    vector_coefficient = inflow
  []
  [temperature_ic]
    type = MFEMScalarIC
    variable = temperature
    coefficient = front
  []
[]

[Kernels]
  [u_dt]
    type = MFEMINSTimeDerivativeKernel
    variable = velocity
    density = 1.0
  []
  [T_dt]
    type = MFEMINSEnergyTimeDerivativeKernel
    variable = temperature
    density = 1.0
    specific_heat = 1.0
  []
  [T_adv]
    type = MFEMINSEnergyAdvectionKernel
    variable = temperature
    velocity = velocity
    density = 1.0
    specific_heat = 1.0
  []
  [T_stab]
    type = MFEMINSEnergyStabilizationKernel
    variable = temperature
    velocity = velocity
    density = 1.0
    specific_heat = 1.0
    thermal_conductivity = 0.0
  []
[]

[BCs]
  [u_inflow]
    type = MFEMINSInflowBC
    variable = velocity
    boundary = 'left'
    velocity = inflow
  []
  [T_inflow]
    type = MFEMScalarDirichletBC
    variable = temperature
    boundary = 'left'
    coefficient = 1.0
  []
[]

[Solvers]
  [amg_u]
    type = MFEMHypreBoomerAMG
    print_level = 0
  []
  [amg_T]
    type = MFEMHypreBoomerAMG
    print_level = 0
  []
  [block_prec]
    type = MFEMBlockDiagonalPreconditioner
    variables = 'velocity temperature'
    blocks = 'amg_u amg_T'
  []
  [gmres]
    type = MFEMGMRESSolver
    preconditioner = block_prec
    l_tol = 1e-12
    l_max_its = 200
    print_level = 0
  []
  [newton]
    type = MFEMNewtonNonlinearSolver
    max_its = 20
    rel_tol = 1e-10
    abs_tol = 1e-12
    print_level = 0
  []
[]

[Executioner]
  type = MFEMTransient
  device = cpu
  dt = 0.002
  start_time = 0.0
  end_time = 0.4
[]

[Postprocessors]
  [L2_error]
    type = MFEML2Error
    variable = temperature
    function = front
  []
[]

[Outputs]
  csv = true
  file_base = OutputData/energy_front
[]
