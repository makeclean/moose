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
 * Interior-face SIPG viscous diffusion kernel for H(div) (RT) and DG (L2) velocity spaces.
 */
class MFEMINSHDivViscousDGKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMINSHDivViscousDGKernel(const InputParameters & parameters);

  mfem::BilinearFormIntegrator * createBFIntegrator() override;
  bool isDGKernel() const override { return true; }

protected:
  mfem::Coefficient & _mu;
  const mfem::real_t _sigma;
};

#endif
