//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSStabilizationKernel.h"
#include "INSStabilizationIntegrator.h"
#include "MFEMProblem.h"
#include <algorithm>

registerMooseObject("MFEMNavierStokesApp", MFEMINSStabilizationKernel);

InputParameters
MFEMINSStabilizationKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds coupled SUPG, PSPG, and LSIC (grad-div) stabilization for "
                             "equal-order incompressible Navier-Stokes (P1-P1 / Q1-Q1).");
  params.addRequiredParam<VariableName>("pressure", "Name of the pressure MFEM variable.");
  params.addParam<MFEMScalarCoefficientName>("density", "1.0", "Fluid density scalar coefficient.");
  params.addParam<MFEMScalarCoefficientName>(
      "viscosity", "1.0", "Dynamic viscosity scalar coefficient.");
  params.addParam<bool>("supg", true, "Enable SUPG momentum stabilization.");
  params.addParam<bool>("pspg", true, "Enable PSPG pressure stabilization.");
  params.addParam<mfem::real_t>("lsic_scale", 0.0, "LSIC / grad-div stabilization multiplier.");
  params.addParam<mfem::real_t>("tau_scale", 1.0, "Multiplier on the stabilization parameter tau.");
  return params;
}

MFEMINSStabilizationKernel::MFEMINSStabilizationKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _pressure_var(getParam<VariableName>("pressure")),
    _rho(getScalarCoefficient("density")),
    _mu(getScalarCoefficient("viscosity")),
    _enable_supg(getParam<bool>("supg")),
    _enable_pspg(getParam<bool>("pspg")),
    _lsic_scale(getParam<mfem::real_t>("lsic_scale")),
    _tau_scale(getParam<mfem::real_t>("tau_scale"))
{
}

mfem::BlockNonlinearFormIntegrator *
MFEMINSStabilizationKernel::createBlockNLIntegrator(
    const std::vector<std::string> & trial_var_names)
{
  auto find_idx = [&](const std::string & name) -> int
  {
    auto it = std::find(trial_var_names.begin(), trial_var_names.end(), name);
    if (it == trial_var_names.end())
      mooseError("MFEMINSStabilizationKernel: variable '",
                 name,
                 "' not found in EquationSystem trial variables.");
    return static_cast<int>(std::distance(trial_var_names.begin(), it));
  };

  return new Moose::MFEM::INSStabilizationIntegrator(find_idx(_test_var_name),
                                                     find_idx(_pressure_var),
                                                     _rho,
                                                     _mu,
                                                     _enable_supg,
                                                     _enable_pspg,
                                                     _lsic_scale,
                                                     _tau_scale);
}

#endif
