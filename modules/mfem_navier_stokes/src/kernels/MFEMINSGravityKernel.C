//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSGravityKernel.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSGravityKernel);

InputParameters
MFEMINSGravityKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the gravity/body-force linear form integrator "
                             "$(\\rho \\vec g, \\vec v)_\\Omega$ to the momentum equation RHS.");
  params.addParam<MFEMScalarCoefficientName>("density", "1.0", "Fluid density scalar coefficient.");
  params.addRequiredParam<MFEMVectorCoefficientName>(
      "gravity", "Gravity (or body acceleration) vector coefficient.");
  return params;
}

MFEMINSGravityKernel::MFEMINSGravityKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _rho(getScalarCoefficient("density")),
    _gravity(getVectorCoefficient("gravity")),
    _rho_g(_rho, _gravity)
{
}

mfem::LinearFormIntegrator *
MFEMINSGravityKernel::createLFIntegrator()
{
  return new mfem::VectorDomainLFIntegrator(_rho_g);
}

#endif
