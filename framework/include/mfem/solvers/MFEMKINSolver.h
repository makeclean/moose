//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#if defined(MOOSE_MFEM_ENABLED) && defined(MFEM_USE_SUNDIALS)

#pragma once

#include "MFEMNonlinearSolverBase.h"

/**
 * MooseObject wrapper for mfem::KINSolver (SUNDIALS KINSOL nonlinear solver).
 */
class MFEMKINSolver : public Moose::MFEM::NonlinearSolverBase
{
public:
  static InputParameters validParams();

  MFEMKINSolver(const InputParameters & parameters);

  void ConstructSolver() override;
  void SetLinearSolver(mfem::Solver & solver) override;
  bool RequiresGradient() const override { return _requires_gradient; }
  bool RequiresExternalLinearSolver() const override { return _requires_gradient; }

private:
  bool _requires_gradient;
};

#endif
