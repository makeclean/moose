# Regression Test Porting Notes (`modules/navier_stokes` -> `modules/mfem_navier_stokes`)

## Current Scope
- **Ported / Active**: Native MFEM FE CFD tests exercising `CSVDiff` (via `MFEMVariablePointValueSampler` and `CSV` outputs) and `RunApp` across:
  - Steady & action-configured Taylor-Hood (`Q2-Q1`) Stokes channel flow (Laplace & traction viscous forms) with native `MFEMFGMRESSolver` + `MFEMBlockLowerTriangularPreconditioner` + `MFEMSchurComplementPreconditioner`.
  - Steady nonlinear Incompressible Navier-Stokes (`Q2-Q1` Taylor-Hood and `Q1-Q1` SUPG/PSPG/LSIC stabilized) via `MFEMNewtonNonlinearSolver`.
  - Coupled Boussinesq natural convection (`u`, `p`, `T`).
  - Transient `L2`/DG compressible Euler channel flow (`MFEMCNSAction` + Rusanov/HLLC/Roe fluxes).
- **C++ Unit Tests (`unit/`)**: Exact-vs-FD Jacobian verification for all custom INS and CNS integrators, Riemann flux consistency & conservation, and parallel Stokes block assembly/preconditioning.

## Deferred Future Porting
- **Exodus (`Exodiff`) FE tests (154 test blocks in `modules/navier_stokes/test/tests/finite_element/`)**: `MFEMProblem` writes ParaView (`.pvd`/`.vtu`), Conduit, VisIt, and CSV outputs rather than Exodus `.e`. Porting the remaining `Exodiff`-only benchmarks (RZ cone, Jeffery-Hamel, MMS convergence sweeps, HDG/CG-DG hybrid, PINSFE porous channels, and CNS bump) will require either adding `MFEMVariablePointValueSampler` / `MFEMPostprocessor` CSV gold baselines cross-validated against the libMesh Exodus golds, or adding an Exodus export/comparison bridge.
- **PETSc Jacobian testers (16 blocks: `PetscJacobianTester`, `AnalyzeJacobian`)**: Superseded in `modules/mfem_navier_stokes` by C++ GoogleTest finite-difference Jacobian verification in `unit/src/MFEMINSJacobianTest.C` and `unit/src/MFEMCNSJacobianAndFluxTest.C`.
- **`KINSolver` tests**: `MFEMKINSolver` is implemented under `#ifdef MFEM_USE_SUNDIALS`; dedicated KINSOL tests should be enabled once MFEM is built with SUNDIALS.
