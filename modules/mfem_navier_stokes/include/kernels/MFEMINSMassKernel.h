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

#include "MFEMMixedBilinearFormKernel.h"

/**
 * Incompressible mass continuity kernel: -\int_\Omega (\nabla \cdot u) q \, d\Omega.
 */
class MFEMINSMassKernel : public MFEMMixedBilinearFormKernel
{
public:
  static InputParameters validParams();

  MFEMINSMassKernel(const InputParameters & parameters);

  mfem::BilinearFormIntegrator * createMBFIntegrator() override;

protected:
  mfem::ConstantCoefficient _sign_coef;
};

#endif
