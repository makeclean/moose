# Transient nonlinear heat equation used to exercise time step cutback after a failed inner linear
# solve. The first step starts at dt = 5e-3 with an initial residual of 0.026. That exceeds the
# nonlinear absolute tolerance of 0.02, so the step needs a linear solve, but FGMRES is limited to a
# single iteration and cannot converge. The step must therefore be rejected and retried at
# dt = 2.5e-3, where the initial residual of 0.013 is already below the tolerance.
kappa = 0.5
alpha = 1e-2

[Mesh]
  type = MFEMFileMesh
  file = ../mesh/star.mesh
  uniform_refine = 1
[]

[Problem]
  type = MFEMProblem
[]

[FESpaces]
  [H1FESpace]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = SECOND
  []
[]

[Variables]
  [temperature]
    type = MFEMVariable
    fespace = H1FESpace
  []
[]

[Functions]
  [initial]
    type = ParsedFunction
    expression = 'if((x*x + y*y > 0.251), 1.0, 2.0)'
  []
  [diffusivity_temperature_dependence]
    type = MFEMParsedFunction
    expression = 'alpha * temperature'
    symbol_names = 'alpha temperature'
    symbol_values = '${alpha} temperature'
  []
[]

[ICs]
  [diffused_ic]
    type = MFEMScalarIC
    coefficient = initial
    variable = temperature
  []
[]

[Solvers]
  [nl]
    type = MFEMNewtonNonlinearSolver
    max_its = 10
    abs_tol = 0.02
    rel_tol = 0.02
    print_level = 1
  []
  [main]
    type = MFEMFGMRESSolver
    l_max_its = 1
    print_level = 0
  []
[]

[Kernels]
  [nl_diffusion]
    type = MFEMNLDiffusionKernel
    variable = temperature
    k_coefficient = diffusivity_temperature_dependence
    dk_du_coefficient = ${alpha}
  []
  [linear_diffusion]
    type = MFEMDiffusionKernel
    variable = temperature
    coefficient = ${kappa}
  []
  [dT_dt]
    type = MFEMTimeDerivativeMassKernel
    variable = temperature
  []
[]

[Executioner]
  type = MFEMTransient
  device = cpu
  assembly_level = legacy
  start_time = 0.0
  end_time = 0.005
  dtmin = 1e-6

  [TimeSteppers]
    [ConstDT]
      type = ConstantDT
      dt = 5e-3
      growth_factor = 1
      cutback_factor_at_failure = 0.5
    []
  []
[]

[VectorPostprocessors]
  [temperature]
    type = MFEMVariablePointValueSampler
    variables = 'temperature'
    points = '0.0 0.0 0.0
              0.5 0.0 0.0
              0.3 0.3 0.0'
  []
[]

[Outputs]
  file_base = cutback_linear

  [csv]
    type = CSV
    execute_on = TIMESTEP_END
  []
[]
