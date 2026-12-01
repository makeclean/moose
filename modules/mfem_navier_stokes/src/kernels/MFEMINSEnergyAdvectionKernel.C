//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSEnergyAdvectionKernel.h"
#include "INSCoupledIntegrators.h"
#include "MFEMProblem.h"
#include <algorithm>

registerMooseObject("MFEMNavierStokesApp", MFEMINSEnergyAdvectionKernel);

InputParameters
MFEMINSEnergyAdvectionKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds coupled energy or passive scalar advection "
                             "$(\\rho c_p (u \\cdot \\nabla T), w)_\\Omega$ with exact Jacobians.");
  params.addRequiredParam<VariableName>("velocity", "Name of the velocity MFEM variable.");
  params.addParam<MFEMScalarCoefficientName>("density", "1.0", "Fluid density scalar coefficient.");
  params.addParam<MFEMScalarCoefficientName>(
      "specific_heat", "1.0", "Specific heat capacity c_p (set 1.0 for passive scalar transport).");
  return params;
}

MFEMINSEnergyAdvectionKernel::MFEMINSEnergyAdvectionKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _velocity_var(getParam<VariableName>("velocity")),
    _rho(getScalarCoefficient("density")),
    _cp(getScalarCoefficient("specific_heat"))
{
}

mfem::BlockNonlinearFormIntegrator *
MFEMINSEnergyAdvectionKernel::createBlockNLIntegrator(
    const std::vector<std::string> & trial_var_names)
{
  auto find_idx = [&](const std::string & name) -> int
  {
    auto it = std::find(trial_var_names.begin(), trial_var_names.end(), name);
    if (it == trial_var_names.end())
      mooseError("MFEMINSEnergyAdvectionKernel: variable '", name, "' not found in EquationSystem.");
    return static_cast<int>(std::distance(trial_var_names.begin(), it));
  };

  return new Moose::MFEM::INSEnergyAdvectionIntegrator(
      find_idx(_velocity_var), find_idx(_test_var_name), _rho, _cp);
}

#endif
