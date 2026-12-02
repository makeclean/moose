//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSEnergyStabilizationKernel.h"
#include "INSEnergyStabilizationIntegrator.h"
#include "MFEMProblem.h"
#include <algorithm>

registerMooseObject("MFEMNavierStokesApp", MFEMINSEnergyStabilizationKernel);

InputParameters
MFEMINSEnergyStabilizationKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds SUPG stabilization for the advection-diffusion energy equation, "
                             "retaining the conduction term in the strong residual.");
  params.addRequiredParam<VariableName>("velocity", "Name of the velocity MFEM variable.");
  params.addParam<MFEMScalarCoefficientName>("density", "1.0", "Fluid density scalar coefficient.");
  params.addParam<MFEMScalarCoefficientName>(
      "specific_heat", "1.0", "Specific heat capacity c_p (set 1.0 for passive scalar transport).");
  params.addParam<MFEMScalarCoefficientName>(
      "thermal_conductivity", "1.0", "Thermal conductivity scalar coefficient.");
  params.addParam<mfem::real_t>("tau_scale", 1.0, "Multiplier on the stabilization parameter tau.");
  return params;
}

MFEMINSEnergyStabilizationKernel::MFEMINSEnergyStabilizationKernel(
    const InputParameters & parameters)
  : MFEMKernel(parameters),
    _velocity_var(getParam<VariableName>("velocity")),
    _rho(getScalarCoefficient("density")),
    _cp(getScalarCoefficient("specific_heat")),
    _k(getScalarCoefficient("thermal_conductivity")),
    _tau_scale(getParam<mfem::real_t>("tau_scale"))
{
  // The conduction term in the strong residual is evaluated with
  // FiniteElement::CalcPhysLaplacian, which MFEM only implements for H1 elements.
  const auto & fes = *getMFEMProblem().getGridFunction(_test_var_name)->ParFESpace();
  if (!dynamic_cast<const mfem::H1_FECollection *>(fes.FEColl()))
    paramError("variable",
               "SUPG stabilization with the conduction term requires an H1 temperature finite "
               "element space, but '",
               _test_var_name,
               "' uses ",
               fes.FEColl()->Name(),
               ".");
}

mfem::BlockNonlinearFormIntegrator *
MFEMINSEnergyStabilizationKernel::createBlockNLIntegrator(
    const std::vector<std::string> & trial_var_names)
{
  auto find_idx = [&](const std::string & name) -> int
  {
    auto it = std::find(trial_var_names.begin(), trial_var_names.end(), name);
    if (it == trial_var_names.end())
      mooseError("MFEMINSEnergyStabilizationKernel: variable '",
                 name,
                 "' not found in EquationSystem.");
    return static_cast<int>(std::distance(trial_var_names.begin(), it));
  };

  return new Moose::MFEM::INSEnergyStabilizationIntegrator(
      find_idx(_velocity_var), find_idx(_test_var_name), _rho, _cp, _k, _tau_scale);
}

#endif
