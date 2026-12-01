//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSEnergyTimeDerivativeKernel.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSEnergyTimeDerivativeKernel);

InputParameters
MFEMINSEnergyTimeDerivativeKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the transient energy/scalar mass integrator "
                             "$(\\rho c_p \\partial T / \\partial t, w)_\\Omega$.");
  params.addParam<MFEMScalarCoefficientName>("density", "1.0", "Fluid density scalar coefficient.");
  params.addParam<MFEMScalarCoefficientName>(
      "specific_heat", "1.0", "Specific heat capacity c_p.");
  return params;
}

MFEMINSEnergyTimeDerivativeKernel::MFEMINSEnergyTimeDerivativeKernel(
    const InputParameters & parameters)
  : MFEMKernel(parameters),
    _var_dot_name(getMFEMProblem().getProblemData().time_derivative_map.getTimeDerivativeName(
        _test_var_name)),
    _rho(getScalarCoefficient("density")),
    _cp(getScalarCoefficient("specific_heat")),
    _rho_cp(_rho, _cp)
{
}

mfem::BilinearFormIntegrator *
MFEMINSEnergyTimeDerivativeKernel::createBFIntegrator()
{
  return new mfem::MassIntegrator(_rho_cp);
}

#endif
