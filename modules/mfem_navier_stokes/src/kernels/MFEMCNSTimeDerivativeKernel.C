//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMCNSTimeDerivativeKernel.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMCNSTimeDerivativeKernel);

InputParameters
MFEMCNSTimeDerivativeKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the conservative-state vector mass time derivative "
                             "$(\\partial U / \\partial t, V)_\\Omega$ for compressible DG.");
  return params;
}

MFEMCNSTimeDerivativeKernel::MFEMCNSTimeDerivativeKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _var_dot_name(
        getMFEMProblem().getProblemData().time_derivative_map.getTimeDerivativeName(_test_var_name))
{
}

mfem::BilinearFormIntegrator *
MFEMCNSTimeDerivativeKernel::createBFIntegrator()
{
  auto * integ = new mfem::VectorMassIntegrator();
  const int vdim = getMFEMProblem().getGridFunction(_test_var_name)->FESpace()->GetVDim();
  integ->SetVDim(vdim);
  return integ;
}

#endif
