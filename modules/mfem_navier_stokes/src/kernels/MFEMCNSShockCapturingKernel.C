//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMCNSShockCapturingKernel.h"
#include "CNSIntegrators.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMCNSShockCapturingKernel);

InputParameters
MFEMCNSShockCapturingKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds Persson-Peraire element-wise artificial viscosity for "
                             "compressible DG shock capturing.");
  params.addParam<mfem::real_t>("gamma", 1.4, "Ratio of specific heats.");
  params.addParam<mfem::real_t>("epsilon_scale", 0.5, "Artificial viscosity scaling coefficient.");
  params.addParam<mfem::real_t>("kappa", 2.0, "Smoothness transition width parameter.");
  params.addParam<mfem::real_t>("s0_offset", 0.0, "Offset added to reference smoothness threshold.");
  return params;
}

MFEMCNSShockCapturingKernel::MFEMCNSShockCapturingKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _gamma(getParam<mfem::real_t>("gamma")),
    _eps_scale(getParam<mfem::real_t>("epsilon_scale")),
    _kappa(getParam<mfem::real_t>("kappa")),
    _s0_offset(getParam<mfem::real_t>("s0_offset"))
{
}

mfem::NonlinearFormIntegrator *
MFEMCNSShockCapturingKernel::createNLIntegrator()
{
  return new Moose::MFEM::CNS::CNSShockCapturingIntegrator(
      _gamma, _eps_scale, _kappa, _s0_offset);
}

#endif
