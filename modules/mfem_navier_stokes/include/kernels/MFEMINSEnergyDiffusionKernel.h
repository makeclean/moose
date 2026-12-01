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
 * Energy / passive scalar diffusion kernel: (k \nabla T, \nabla w)_\Omega.
 */
class MFEMINSEnergyDiffusionKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMINSEnergyDiffusionKernel(const InputParameters & parameters);

  mfem::BilinearFormIntegrator * createBFIntegrator() override;

protected:
  mfem::Coefficient & _k;
};

#endif
