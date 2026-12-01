//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSHDivViscousDGKernel.h"
#include "INSCoupledIntegrators.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSHDivViscousDGKernel);

InputParameters
MFEMINSHDivViscousDGKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the SIPG interior-face viscous diffusion integrator for H(div) "
                             "(RT) and DG (L2) incompressible velocity spaces.");
  params.addParam<MFEMScalarCoefficientName>(
      "viscosity", "1.0", "Dynamic viscosity scalar coefficient.");
  params.addParam<mfem::real_t>(
      "sigma", 20.0, "Interior penalty parameter sigma > 0 for SIPG stability.");
  return params;
}

MFEMINSHDivViscousDGKernel::MFEMINSHDivViscousDGKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _mu(getScalarCoefficient("viscosity")),
    _sigma(getParam<mfem::real_t>("sigma"))
{
}

mfem::BilinearFormIntegrator *
MFEMINSHDivViscousDGKernel::createBFIntegrator()
{
  return new Moose::MFEM::INSHDivViscousDGIntegrator(_mu, _sigma);
}

#endif
