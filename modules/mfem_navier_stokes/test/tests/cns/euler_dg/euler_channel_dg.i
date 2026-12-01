[Mesh]
  [gen]
    type = MFEMGeneratedMeshGenerator
    dim = 2
    nx = 6
    ny = 3
    xmax = 1.0
    ymax = 0.5
  []
[]

[Problem]
  type = MFEMProblem
[]

[Modules]
  [MFEMNavierStokes]
    [Compressible]
      state = U
      dimension = 2
      order = 1
      gamma = 1.4
      flux = rusanov
      transient = true
      slip_wall_boundaries = 'bottom top'
      supersonic_outlet_boundaries = 'right'
    []
  []
[]

[ICs]
  [U_ic]
    type = MFEMCNSInitialCondition
    variable = U
    state = '1.0 2.0 0.0 4.5'
  []
[]

[BCs]
  [inlet]
    type = MFEMCNSBoundaryBC
    variable = U
    boundary = 'left'
    gamma = 1.4
    flux = rusanov
    bc_type = supersonic_inlet
    farfield_state = '1.0 2.0 0.0 4.5'
  []
[]

[Solvers]
  [gmres]
    type = MFEMHypreGMRES
    l_tol = 1e-10
    l_max_its = 200
    kdim = 50
    print_level = 0
  []
  [newton]
    type = MFEMNewtonNonlinearSolver
    max_its = 15
    rel_tol = 1e-8
    abs_tol = 1e-10
    print_level = 1
  []
[]

[VectorPostprocessors]
  [probe]
    type = MFEMVariablePointValueSampler
    variables = 'U'
    points = '0.55 0.20 0'
  []
[]

[Executioner]
  type = MFEMTransient
  dt = 0.01
  end_time = 0.02
  device = cpu
[]

[Outputs]
  [csv]
    type = CSV
  []
[]
