//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSConvectionKernel.h"
#include "INSConvectionIntegrator.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSConvectionKernel);

InputParameters
MFEMINSConvectionKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the nonlinear convective acceleration integrator "
                             "$(\\rho (u \\cdot \\nabla) u, v)_\\Omega$ with exact Jacobian.");
  params.addParam<MFEMScalarCoefficientName>("density", "1.0", "Fluid density scalar coefficient.");
  return params;
}

MFEMINSConvectionKernel::MFEMINSConvectionKernel(const InputParameters & parameters)
  : MFEMKernel(parameters), _rho(getScalarCoefficient("density"))
{
}

mfem::NonlinearFormIntegrator *
MFEMINSConvectionKernel::createNLIntegrator()
{
  return new Moose::MFEM::INSConvectionIntegrator(_rho);
}

#endif
