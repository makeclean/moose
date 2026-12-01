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
#include "CNSFluxUtils.h"

/**
 * Compressible Euler DG interior-face Riemann flux kernel (Rusanov, HLLC, or Roe).
 */
class MFEMCNSEulerDGKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMCNSEulerDGKernel(const InputParameters & parameters);

  mfem::NonlinearFormIntegrator * createNLIntegrator() override;
  bool isDGKernel() const override { return true; }

protected:
  const mfem::real_t _gamma;
  Moose::MFEM::CNS::RiemannFluxType _flux_type;
};

#endif
