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
 * Compressible Navier-Stokes SIPG interior-face viscous flux kernel.
 */
class MFEMCNSViscousDGKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMCNSViscousDGKernel(const InputParameters & parameters);

  mfem::NonlinearFormIntegrator * createNLIntegrator() override;
  bool isDGKernel() const override { return true; }

protected:
  const mfem::real_t _gamma;
  const mfem::real_t _R;
  mfem::Coefficient & _mu;
  mfem::Coefficient & _k;
  const mfem::real_t _sigma;
};

#endif
