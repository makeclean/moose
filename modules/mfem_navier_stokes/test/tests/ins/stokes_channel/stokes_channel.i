[Mesh]
  [gen]
    type = MFEMGeneratedMeshGenerator
    dim = 2
    nx = 8
    ny = 4
    xmin = 0.0
    xmax = 2.0
    ymin = 0.0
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
  [inlet_vel]
    type = ParsedVectorFunction
    expression_x = '4.0 * y * (1.0 - y)'
    expression_y = '0.0'
  []
[]

[Kernels]
  [viscous]
    type = MFEMINSViscousKernel
    variable = velocity
    viscosity = 1.0
    form = laplace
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
[]

[BCs]
  [walls]
    type = MFEMINSNoSlipBC
    variable = velocity
    boundary = 'bottom top'
  []
  [inlet]
    type = MFEMINSInflowBC
    variable = velocity
    boundary = 'left'
    velocity = inlet_vel
  []
  [outlet]
    type = MFEMINSOutflowBC
    variable = velocity
    boundary = 'right'
    pressure = 0.0
  []
[]

[Solvers]
  [amg_u]
    type = MFEMHypreBoomerAMG
    print_level = 0
  []
  [schur_p]
    type = MFEMSchurComplementPreconditioner
    schur_type = mass_matrix
    velocity_block = 0
    pressure_block = 1
    viscosity = 1.0
  []
  [block_prec]
    type = MFEMBlockLowerTriangularPreconditioner
    blocks = 'amg_u schur_p'
  []
  [fgmres]
    type = MFEMFGMRESSolver
    preconditioner = block_prec
    l_tol = 1e-10
    l_max_its = 200
    kdim = 50
    print_level = 1
  []
[]

[VectorPostprocessors]
  [centerline]
    type = MFEMVariablePointValueSampler
    variables = 'velocity pressure'
    points = '1.0 0.25 0
              1.0 0.50 0
              1.0 0.75 0'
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
