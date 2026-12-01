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
 * Element-wise Persson-Peraire shock-capturing artificial viscosity kernel for compressible DG.
 */
class MFEMCNSShockCapturingKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMCNSShockCapturingKernel(const InputParameters & parameters);

  mfem::NonlinearFormIntegrator * createNLIntegrator() override;

protected:
  const mfem::real_t _gamma;
  const mfem::real_t _eps_scale;
  const mfem::real_t _kappa;
  const mfem::real_t _s0_offset;
};

#endif
