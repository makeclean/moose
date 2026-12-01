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
 * Incompressible Navier-Stokes viscous stress kernel in either Laplace (\mu \nabla u : \nabla v)
 * or traction (\mu (\nabla u + \nabla u^T) : \nabla v) form.
 */
class MFEMINSViscousKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMINSViscousKernel(const InputParameters & parameters);

  mfem::BilinearFormIntegrator * createBFIntegrator() override;

protected:
  mfem::Coefficient & _mu;
  const bool _traction_form;
};

#endif
