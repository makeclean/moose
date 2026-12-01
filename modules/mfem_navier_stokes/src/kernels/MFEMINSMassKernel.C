//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSMassKernel.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSMassKernel);

InputParameters
MFEMINSMassKernel::validParams()
{
  InputParameters params = MFEMMixedBilinearFormKernel::validParams();
  params.addClassDescription("Adds the incompressible mass continuity mixed bilinear form "
                             "integrator $-(\\nabla \\cdot u, q)_\\Omega$.");
  params.addParam<mfem::real_t>(
      "sign", -1.0, "Sign multiplier for the divergence term (default -1 for symmetric saddle point).");
  return params;
}

MFEMINSMassKernel::MFEMINSMassKernel(const InputParameters & parameters)
  : MFEMMixedBilinearFormKernel(parameters), _sign_coef(getParam<mfem::real_t>("sign"))
{
}

mfem::BilinearFormIntegrator *
MFEMINSMassKernel::createMBFIntegrator()
{
  return new mfem::VectorDivergenceIntegrator(_sign_coef);
}

#endif
