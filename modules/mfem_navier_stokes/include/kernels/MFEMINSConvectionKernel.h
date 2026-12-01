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
 * Nonlinear incompressible Navier-Stokes convective acceleration kernel:
 *   (\rho (u \cdot \nabla) u, v)_\Omega with exact analytical Jacobian.
 */
class MFEMINSConvectionKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMINSConvectionKernel(const InputParameters & parameters);

  mfem::NonlinearFormIntegrator * createNLIntegrator() override;

protected:
  mfem::Coefficient & _rho;
};

#endif
