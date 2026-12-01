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
 * Wrapper for mfem::BlockLowerTriangularPreconditioner operating on multi-variable EquationSystems.
 */
class MFEMBlockLowerTriangularPreconditioner : public Moose::MFEM::LinearSolverBase
{
public:
  static InputParameters validParams();

  MFEMBlockLowerTriangularPreconditioner(const InputParameters & parameters);

  void ConstructSolver() override;

  /// Rebuild the internal BlockLowerTriangularPreconditioner from the current EquationSystem blocks
  void UpdateBlockOperator(const mfem::Operator & op);

protected:
  void SetOperatorImpl(const mfem::Operator & op) override;

private:
  const std::vector<MFEMSolverName> _block_solver_names;
  const std::vector<VariableName> _variable_names;
  std::vector<std::shared_ptr<Moose::MFEM::LinearSolverBase>> _block_solvers;
  mfem::Array<int> _offsets;
  std::unique_ptr<mfem::BlockLowerTriangularPreconditioner> _bprec;
};

#endif
