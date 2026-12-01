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
 * Energy / passive scalar time derivative kernel: (\rho c_p \partial T / \partial t, w)_\Omega.
 */
class MFEMINSEnergyTimeDerivativeKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMINSEnergyTimeDerivativeKernel(const InputParameters & parameters);

  mfem::BilinearFormIntegrator * createBFIntegrator() override;
  const VariableName & getTrialVariableName() const override { return _var_dot_name; }

protected:
  const VariableName _var_dot_name;
  mfem::Coefficient & _rho;
  mfem::Coefficient & _cp;
  mfem::ProductCoefficient _rho_cp;
};

#endif
