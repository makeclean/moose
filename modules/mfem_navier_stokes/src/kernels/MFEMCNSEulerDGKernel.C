//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMCNSEulerDGKernel.h"
#include "CNSIntegrators.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMCNSEulerDGKernel);

InputParameters
MFEMCNSEulerDGKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the compressible Euler DG interior-face Riemann flux integrator "
                             "supporting Rusanov (Lax-Friedrichs), HLLC, and Roe numerical fluxes.");
  params.addParam<mfem::real_t>("gamma", 1.4, "Ratio of specific heats.");
  MooseEnum fluxes("rusanov hllc roe", "rusanov");
  params.addParam<MooseEnum>("flux", fluxes, "Numerical Riemann flux scheme.");
  return params;
}

MFEMCNSEulerDGKernel::MFEMCNSEulerDGKernel(const InputParameters & parameters)
  : MFEMKernel(parameters), _gamma(getParam<mfem::real_t>("gamma"))
{
  const std::string f = getParam<MooseEnum>("flux");
  if (f == "hllc")
    _flux_type = Moose::MFEM::CNS::RiemannFluxType::HLLC;
  else if (f == "roe")
    _flux_type = Moose::MFEM::CNS::RiemannFluxType::ROE;
  else
    _flux_type = Moose::MFEM::CNS::RiemannFluxType::RUSANOV;
}

mfem::NonlinearFormIntegrator *
MFEMCNSEulerDGKernel::createNLIntegrator()
{
  return new Moose::MFEM::CNS::CNSEulerFaceFluxIntegrator(_gamma, _flux_type);
}

#endif
