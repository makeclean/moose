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

#include "MFEMLORLinearSolverBase.h"

/**
 * Wrapper for mfem::FGMRESSolver (Flexible GMRES), supporting variable and block preconditioners.
 */
class MFEMFGMRESSolver : public Moose::MFEM::LORLinearSolverBase<mfem::FGMRESSolver>
{
public:
  static InputParameters validParams();

  MFEMFGMRESSolver(const InputParameters & parameters);

  void ConstructSolver() override;

protected:
  virtual void SetSolverParameters(mfem::FGMRESSolver & solver) override;

  virtual void SetPreconditionerImpl() override
  {
    cast_ref<mfem::FGMRESSolver &>(GetSolver()).SetPreconditioner(_preconditioner->GetSolver());
  }
};

#endif
