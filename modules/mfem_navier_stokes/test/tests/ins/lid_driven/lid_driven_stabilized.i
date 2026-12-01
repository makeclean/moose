[Mesh]
  [gen]
    type = MFEMGeneratedMeshGenerator
    dim = 2
    nx = 8
    ny = 8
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
    fec_order = FIRST
  []
  [p_fe]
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
[]

[Functions]
  [lid_vel]
    type = ParsedVectorFunction
    expression_x = 'if(y > 0.999, 16.0 * x * x * (1.0 - x) * (1.0 - x), 0.0)'
    expression_y = '0.0'
  []
[]

[Kernels]
  [viscous]
    type = MFEMINSViscousKernel
    variable = velocity
    viscosity = 0.1
    form = laplace
  []
  [convection]
    type = MFEMINSConvectionKernel
    variable = velocity
    density = 1.0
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
  [stab]
    type = MFEMINSStabilizationKernel
    variable = velocity
    pressure = pressure
    density = 1.0
    viscosity = 0.1
    supg = true
    pspg = true
    lsic_scale = 0.1
  []
[]

[BCs]
  [walls_and_lid]
    type = MFEMINSInflowBC
    variable = velocity
    boundary = 'bottom left right top'
    velocity = lid_vel
  []
  [p_pin]
    type = MFEMScalarDirichletBC
    variable = pressure
    boundary = 'bottom'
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
  [block_prec]
    type = MFEMBlockLowerTriangularPreconditioner
    variables = 'velocity pressure'
    blocks = 'amg_u schur_p'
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
    variables = 'velocity pressure'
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
