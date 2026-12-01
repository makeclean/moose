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
 * Coupled SUPG/PSPG/LSIC stabilization kernel for equal-order (e.g., P1-P1 / Q1-Q1)
 * incompressible Navier-Stokes formulations.
 */
class MFEMINSStabilizationKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMINSStabilizationKernel(const InputParameters & parameters);

  std::vector<VariableName> getCoupledVariableNames() const override { return {_pressure_var}; }

  mfem::BlockNonlinearFormIntegrator *
  createBlockNLIntegrator(const std::vector<std::string> & trial_var_names) override;

protected:
  const VariableName _pressure_var;
  mfem::Coefficient & _rho;
  mfem::Coefficient & _mu;
  const bool _enable_supg;
  const bool _enable_pspg;
  const mfem::real_t _lsic_scale;
  const mfem::real_t _tau_scale;
};

#endif
