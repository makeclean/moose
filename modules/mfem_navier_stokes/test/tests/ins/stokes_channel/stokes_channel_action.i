[Mesh]
  [gen]
    type = MFEMGeneratedMeshGenerator
    dim = 2
    nx = 8
    ny = 4
    xmax = 2.0
    ymax = 1.0
  []
[]

[Problem]
  type = MFEMProblem
[]

[Modules]
  [MFEMNavierStokes]
    [Incompressible]
      velocity = velocity
      pressure = pressure
      fe_pair = taylor_hood
      density = 1.0
      viscosity = 1.0
      viscous_form = laplace
      convection = false
      outflow_boundaries = 'right'
    []
  []
[]

[Functions]
  [inlet_vel]
    type = ParsedVectorFunction
    expression_x = 'if(x < 1e-6, 4.0 * y * (1.0 - y), 0.0)'
    expression_y = '0.0'
  []
[]

[BCs]
  [inlet_and_walls]
    type = MFEMINSInflowBC
    variable = velocity
    boundary = 'left bottom top'
    velocity = inlet_vel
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
    velocity_variable = velocity
    pressure_variable = pressure
    viscosity = 1.0
  []
  [block_prec]
    type = MFEMBlockLowerTriangularPreconditioner
    variables = 'velocity pressure'
    blocks = 'amg_u schur_p'
  []
  [fgmres]
    type = MFEMFGMRESSolver
    preconditioner = block_prec
    l_tol = 1e-10
    l_max_its = 200
    kdim = 50
    print_level = 0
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
