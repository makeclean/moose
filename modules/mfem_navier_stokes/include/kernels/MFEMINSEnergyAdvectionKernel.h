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
 * Coupled energy / passive scalar advection kernel: (\rho c_p (u \cdot \nabla T), w)_\Omega
 * with exact (T, T) and (T, u) Jacobians.
 */
class MFEMINSEnergyAdvectionKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMINSEnergyAdvectionKernel(const InputParameters & parameters);

  std::vector<VariableName> getCoupledVariableNames() const override { return {_velocity_var}; }

  mfem::BlockNonlinearFormIntegrator *
  createBlockNLIntegrator(const std::vector<std::string> & trial_var_names) override;

protected:
  const VariableName _velocity_var;
  mfem::Coefficient & _rho;
  mfem::Coefficient & _cp;
};

#endif
