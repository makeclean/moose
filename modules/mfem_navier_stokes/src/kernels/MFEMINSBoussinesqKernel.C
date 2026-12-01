//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSBoussinesqKernel.h"
#include "INSCoupledIntegrators.h"
#include "MFEMProblem.h"
#include <algorithm>

registerMooseObject("MFEMNavierStokesApp", MFEMINSBoussinesqKernel);

InputParameters
MFEMINSBoussinesqKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the Boussinesq buoyancy term "
                             "$\\rho_0 \\beta (T - T_{\\text{ref}}) \\vec g$ to the incompressible "
                             "momentum equation.");
  params.addRequiredParam<VariableName>("temperature", "Name of the temperature MFEM variable.");
  params.addParam<MFEMScalarCoefficientName>("density", "1.0", "Reference density rho_0.");
  params.addRequiredParam<MFEMScalarCoefficientName>(
      "thermal_expansion", "Thermal expansion coefficient beta.");
  params.addParam<MFEMScalarCoefficientName>(
      "ref_temperature", "0.0", "Reference temperature T_ref.");
  params.addRequiredParam<MFEMVectorCoefficientName>("gravity", "Gravity vector coefficient.");
  return params;
}

MFEMINSBoussinesqKernel::MFEMINSBoussinesqKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _temperature_var(getParam<VariableName>("temperature")),
    _rho0(getScalarCoefficient("density")),
    _alpha(getScalarCoefficient("thermal_expansion")),
    _T_ref(getScalarCoefficient("ref_temperature")),
    _gravity(getVectorCoefficient("gravity"))
{
}

mfem::BlockNonlinearFormIntegrator *
MFEMINSBoussinesqKernel::createBlockNLIntegrator(const std::vector<std::string> & trial_var_names)
{
  auto find_idx = [&](const std::string & name) -> int
  {
    auto it = std::find(trial_var_names.begin(), trial_var_names.end(), name);
    if (it == trial_var_names.end())
      mooseError("MFEMINSBoussinesqKernel: variable '", name, "' not found in EquationSystem.");
    return static_cast<int>(std::distance(trial_var_names.begin(), it));
  };

  return new Moose::MFEM::INSBoussinesqIntegrator(
      find_idx(_test_var_name), find_idx(_temperature_var), _rho0, _alpha, _T_ref, _gravity);
}

#endif
