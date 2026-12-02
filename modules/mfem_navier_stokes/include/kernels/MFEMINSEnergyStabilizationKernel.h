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
 * SUPG stabilization kernel for the advection-diffusion energy equation, retaining the conduction
 * term in the strong residual:
 *   \int_\Omega \tau (\rho c_p u \cdot \nabla T - k \nabla^2 T) (u \cdot \nabla w).
 * The temperature variable must use an H1 finite element space, because the strong residual is
 * evaluated with second derivatives of the shape functions.
 */
class MFEMINSEnergyStabilizationKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMINSEnergyStabilizationKernel(const InputParameters & parameters);

  std::vector<VariableName> getCoupledVariableNames() const override { return {_velocity_var}; }

  mfem::BlockNonlinearFormIntegrator *
  createBlockNLIntegrator(const std::vector<std::string> & trial_var_names) override;

protected:
  const VariableName _velocity_var;
  mfem::Coefficient & _rho;
  mfem::Coefficient & _cp;
  mfem::Coefficient & _k;
  const mfem::real_t _tau_scale;
};

#endif
