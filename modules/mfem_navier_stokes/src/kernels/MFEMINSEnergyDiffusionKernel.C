//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSEnergyDiffusionKernel.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSEnergyDiffusionKernel);

InputParameters
MFEMINSEnergyDiffusionKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds thermal conduction / scalar diffusion "
                             "$(k \\nabla T, \\nabla w)_\\Omega$.");
  params.addParam<MFEMScalarCoefficientName>(
      "thermal_conductivity", "1.0", "Thermal conductivity (or scalar diffusivity) coefficient.");
  return params;
}

MFEMINSEnergyDiffusionKernel::MFEMINSEnergyDiffusionKernel(const InputParameters & parameters)
  : MFEMKernel(parameters), _k(getScalarCoefficient("thermal_conductivity"))
{
}

mfem::BilinearFormIntegrator *
MFEMINSEnergyDiffusionKernel::createBFIntegrator()
{
  return new mfem::DiffusionIntegrator(_k);
}

#endif
