//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#pragma once

#include "MFEMLinearSolverBase.h"

/**
 * Saddle-point Schur-complement preconditioner for the pressure block of mixed flow systems.
 * Supports pressure mass-matrix approximation (optimal for Stokes) and algebraic diagonal-lumped
 * Schur complement S = C - B diag(A)^{-1} B^T (suitable for general Navier-Stokes).
 */
class MFEMSchurComplementPreconditioner : public Moose::MFEM::LinearSolverBase
{
public:
  static InputParameters validParams();

  MFEMSchurComplementPreconditioner(const InputParameters & parameters);

  void ConstructSolver() override;

  /// Rebuild the approximate Schur matrix and inner solver from the current EquationSystem blocks
  void UpdateSchurOperator(const mfem::Operator & op);

protected:
  void SetOperatorImpl(const mfem::Operator & op) override;

private:
  enum class SchurType
  {
    MASS_MATRIX,
    DIAG_SCHUR
  };

  SchurType _schur_type;
  const unsigned int _velocity_block;
  const unsigned int _pressure_block;
  const VariableName _velocity_var;
  const VariableName _pressure_var;
  const mfem::real_t _sign;

  std::shared_ptr<Moose::MFEM::LinearSolverBase> _inner_solver;
  std::unique_ptr<mfem::HypreParMatrix> _schur_matrix;
  std::unique_ptr<mfem::HypreBoomerAMG> _default_amg;
  mfem::Solver * _active_inner = nullptr;
};

#endif
