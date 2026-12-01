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
 * Boussinesq buoyancy kernel coupling temperature T into the momentum equation:
 *   R_u = \int_\Omega \rho_0 \beta (T - T_ref) (g \cdot v) \, d\Omega
 * with exact (u, T) Jacobian.
 */
class MFEMINSBoussinesqKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMINSBoussinesqKernel(const InputParameters & parameters);

  std::vector<VariableName> getCoupledVariableNames() const override { return {_temperature_var}; }

  mfem::BlockNonlinearFormIntegrator *
  createBlockNLIntegrator(const std::vector<std::string> & trial_var_names) override;

protected:
  const VariableName _temperature_var;
  mfem::Coefficient & _rho0;
  mfem::Coefficient & _alpha;
  mfem::Coefficient & _T_ref;
  mfem::VectorCoefficient & _gravity;
};

#endif
