//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMCNSViscousKernel.h"
#include "CNSIntegrators.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMCNSViscousKernel);

InputParameters
MFEMCNSViscousKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the compressible Navier-Stokes viscous stress and heat "
                             "conduction DG volume integrator.");
  params.addParam<mfem::real_t>("gamma", 1.4, "Ratio of specific heats.");
  params.addParam<mfem::real_t>("R", 287.05, "Specific gas constant.");
  params.addParam<MFEMScalarCoefficientName>("viscosity", "1e-5", "Dynamic viscosity coefficient.");
  params.addParam<MFEMScalarCoefficientName>(
      "thermal_conductivity", "0.025", "Thermal conductivity coefficient.");
  return params;
}

MFEMCNSViscousKernel::MFEMCNSViscousKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _gamma(getParam<mfem::real_t>("gamma")),
    _R(getParam<mfem::real_t>("R")),
    _mu(getScalarCoefficient("viscosity")),
    _k(getScalarCoefficient("thermal_conductivity"))
{
}

mfem::NonlinearFormIntegrator *
MFEMCNSViscousKernel::createNLIntegrator()
{
  return new Moose::MFEM::CNS::CNSViscousVolumeIntegrator(_gamma, _R, _mu, _k);
}

#endif
