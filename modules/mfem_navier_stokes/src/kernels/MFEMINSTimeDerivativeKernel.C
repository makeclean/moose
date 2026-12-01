//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSTimeDerivativeKernel.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSTimeDerivativeKernel);

InputParameters
MFEMINSTimeDerivativeKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the transient incompressible momentum mass integrator "
                             "$(\\rho \\partial u / \\partial t, v)_\\Omega$.");
  params.addParam<MFEMScalarCoefficientName>("density", "1.0", "Fluid density scalar coefficient.");
  return params;
}

MFEMINSTimeDerivativeKernel::MFEMINSTimeDerivativeKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _var_dot_name(getMFEMProblem().getProblemData().time_derivative_map.getTimeDerivativeName(
        _test_var_name)),
    _rho(getScalarCoefficient("density"))
{
}

mfem::BilinearFormIntegrator *
MFEMINSTimeDerivativeKernel::createBFIntegrator()
{
  return new mfem::VectorMassIntegrator(_rho);
}

#endif
