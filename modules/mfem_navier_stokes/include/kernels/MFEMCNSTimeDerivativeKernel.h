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

#include "MFEMKernel.h"

/**
 * Compressible DG conservative-state time derivative kernel: (\partial U / \partial t, V)_\Omega.
 */
class MFEMCNSTimeDerivativeKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMCNSTimeDerivativeKernel(const InputParameters & parameters);

  mfem::BilinearFormIntegrator * createBFIntegrator() override;
  const VariableName & getTrialVariableName() const override { return _var_dot_name; }

protected:
  const VariableName _var_dot_name;
};

#endif
