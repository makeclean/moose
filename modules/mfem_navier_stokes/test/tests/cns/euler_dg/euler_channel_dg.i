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

[FunctorMaterials]
  [ic_mat]
    type = MFEMGenericFunctorVectorMaterial
    prop_names = 'U0'
    prop_values = '{1.0 2.0 0.0 4.5}'
  []
[]

[ICs]
  [U_ic]
    type = MFEMVectorIC
    variable = U
    vector_coefficient = U0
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
    points = '0.5 0.25 0'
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
