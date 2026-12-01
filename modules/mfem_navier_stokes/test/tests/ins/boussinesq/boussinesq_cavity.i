[Mesh]
  [gen]
    type = MFEMGeneratedMeshGenerator
    dim = 2
    nx = 6
    ny = 6
    xmax = 1.0
    ymax = 1.0
  []
[]

[Problem]
  type = MFEMProblem
[]

[FESpaces]
  [vel_fe]
    type = MFEMVectorFESpace
    fec_type = H1
    fec_order = SECOND
  []
  [p_fe]
    type = MFEMScalarFESpace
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
  [pressure]
    type = MFEMVariable
    fespace = p_fe
  []
  [temperature]
    type = MFEMVariable
    fespace = T_fe
  []
[]

[Functions]
  [gravity_vec]
    type = ParsedVectorFunction
    expression_x = '0.0'
    expression_y = '-9.81'
  []
[]

[Kernels]
  [viscous]
    type = MFEMINSViscousKernel
    variable = velocity
    viscosity = 0.1
  []
  [convection]
    type = MFEMINSConvectionKernel
    variable = velocity
    density = 1.0
  []
  [boussinesq]
    type = MFEMINSBoussinesqKernel
    variable = velocity
    temperature = temperature
    density = 1.0
    thermal_expansion = 0.01
    ref_temperature = 0.5
    gravity = gravity_vec
  []
  [grad_p]
    type = MFEMINSGradPressureKernel
    variable = velocity
    trial_variable = pressure
  []
  [mass]
    type = MFEMINSMassKernel
    variable = pressure
    trial_variable = velocity
  []
  [T_adv]
    type = MFEMINSEnergyAdvectionKernel
    variable = temperature
    velocity = velocity
    density = 1.0
    specific_heat = 1.0
  []
  [T_diff]
    type = MFEMINSEnergyDiffusionKernel
    variable = temperature
    thermal_conductivity = 0.1
  []
[]

[BCs]
  [walls]
    type = MFEMINSNoSlipBC
    variable = velocity
    boundary = 'bottom top left right'
  []
  [p_pin]
    type = MFEMScalarDirichletBC
    variable = pressure
    boundary = 'bottom'
    coefficient = 0.0
  []
  [T_hot]
    type = MFEMScalarDirichletBC
    variable = temperature
    boundary = 'left'
    coefficient = 1.0
  []
  [T_cold]
    type = MFEMScalarDirichletBC
    variable = temperature
    boundary = 'right'
    coefficient = 0.0
  []
[]

[Solvers]
  [amg_u]
    type = MFEMHypreBoomerAMG
    print_level = 0
  []
  [schur_p]
    type = MFEMSchurComplementPreconditioner
    schur_type = diag_schur
    velocity_variable = velocity
    pressure_variable = pressure
  []
  [amg_T]
    type = MFEMHypreBoomerAMG
    print_level = 0
  []
  [block_prec]
    type = MFEMBlockLowerTriangularPreconditioner
    variables = 'velocity pressure temperature'
    blocks = 'amg_u schur_p amg_T'
  []
  [fgmres]
    type = MFEMFGMRESSolver
    preconditioner = block_prec
    l_tol = 1e-9
    l_max_its = 300
    kdim = 50
    print_level = 0
  []
  [newton]
    type = MFEMNewtonNonlinearSolver
    max_its = 25
    rel_tol = 1e-8
    abs_tol = 1e-10
    line_search = backtracking
    print_level = 1
  []
[]

[VectorPostprocessors]
  [midline]
    type = MFEMVariablePointValueSampler
    variables = 'velocity temperature'
    points = '0.5 0.25 0
              0.5 0.50 0
              0.5 0.75 0'
  []
[]

[Executioner]
  type = MFEMSteady
  device = cpu
[]

[Outputs]
  [csv]
    type = CSV
  []
[]
