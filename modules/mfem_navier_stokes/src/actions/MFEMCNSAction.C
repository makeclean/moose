//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMCNSAction.h"
#include "MFEMProblem.h"
#include "Factory.h"

registerMooseAction("MFEMNavierStokesApp", MFEMCNSAction, "add_mfem_fespaces");
registerMooseAction("MFEMNavierStokesApp", MFEMCNSAction, "add_variable");
registerMooseAction("MFEMNavierStokesApp", MFEMCNSAction, "add_kernel");
registerMooseAction("MFEMNavierStokesApp", MFEMCNSAction, "add_bc");

InputParameters
MFEMCNSAction::validParams()
{
  InputParameters params = Action::validParams();
  params.addClassDescription("Sets up MFEM L2/DG FE space, conservative state variable, and "
                             "compressible Euler / Navier-Stokes DG kernels and BCs.");
  params.addParam<VariableName>("state", "U", "Conservative state vector variable name.");
  params.addParam<unsigned int>("dimension", 2, "Spatial dimension (1, 2, or 3).");
  params.addParam<unsigned int>("order", 1, "DG polynomial order.");
  params.addParam<mfem::real_t>("gamma", 1.4, "Ratio of specific heats.");
  params.addParam<mfem::real_t>("R", 287.05, "Specific gas constant.");
  MooseEnum fluxes("rusanov hllc roe", "rusanov");
  params.addParam<MooseEnum>("flux", fluxes, "Numerical Riemann flux scheme.");
  params.addParam<bool>("viscous", false, "Include viscous stress and heat conduction DG terms.");
  params.addParam<MFEMScalarCoefficientName>("viscosity", "1e-5", "Dynamic viscosity coefficient.");
  params.addParam<MFEMScalarCoefficientName>(
      "thermal_conductivity", "0.025", "Thermal conductivity coefficient.");
  params.addParam<bool>("shock_capturing", false, "Enable Persson-Peraire shock capturing.");
  params.addParam<bool>("transient", true, "Include conservative time derivative term.");
  params.addParam<std::vector<BoundaryName>>(
      "slip_wall_boundaries", {}, "Boundaries with inviscid slip-wall condition.");
  params.addParam<std::vector<BoundaryName>>(
      "supersonic_outlet_boundaries", {}, "Boundaries with supersonic outflow condition.");
  return params;
}

MFEMCNSAction::MFEMCNSAction(const InputParameters & parameters) : Action(parameters) {}

void
MFEMCNSAction::act()
{
  auto & problem = cast_ref<MFEMProblem &>(*_problem);
  const auto & u_name = getParam<VariableName>("state");
  const unsigned int dim = getParam<unsigned int>("dimension");
  const unsigned int order = getParam<unsigned int>("order");
  const std::string fespace_name = u_name + "_dg_fespace";

  if (_current_task == "add_mfem_fespaces")
  {
    auto fe_params = _factory.getValidParams("MFEMGenericFESpace");
    fe_params.set<std::string>("fec_name") =
        "L2_" + std::to_string(dim) + "D_P" + std::to_string(order);
    fe_params.set<int>("vdim") = static_cast<int>(dim + 2);
    problem.addFESpace("MFEMGenericFESpace", fespace_name, fe_params);
  }
  else if (_current_task == "add_variable")
  {
    auto var_params = _factory.getValidParams("MFEMVariable");
    var_params.set<MFEMFESpaceName>("fespace") = fespace_name;
    if (getParam<bool>("transient"))
      var_params.set<VariableName>("time_derivative") = "d" + u_name + "_dt";
    problem.addVariable("MFEMVariable", u_name, var_params);
  }
  else if (_current_task == "add_kernel")
  {
    const auto gamma = getParam<mfem::real_t>("gamma");
    const auto R = getParam<mfem::real_t>("R");

    auto vol = _factory.getValidParams("MFEMCNSEulerKernel");
    vol.set<VariableName>("variable") = u_name;
    vol.set<mfem::real_t>("gamma") = gamma;
    problem.addKernel("MFEMCNSEulerKernel", _name + "_euler_vol", vol);

    auto face = _factory.getValidParams("MFEMCNSEulerDGKernel");
    face.set<VariableName>("variable") = u_name;
    face.set<mfem::real_t>("gamma") = gamma;
    face.set<MooseEnum>("flux") = getParam<MooseEnum>("flux");
    problem.addKernel("MFEMCNSEulerDGKernel", _name + "_euler_face", face);

    if (getParam<bool>("viscous"))
    {
      const auto & mu = getParam<MFEMScalarCoefficientName>("viscosity");
      const auto & k = getParam<MFEMScalarCoefficientName>("thermal_conductivity");

      auto vvol = _factory.getValidParams("MFEMCNSViscousKernel");
      vvol.set<VariableName>("variable") = u_name;
      vvol.set<mfem::real_t>("gamma") = gamma;
      vvol.set<mfem::real_t>("R") = R;
      vvol.set<MFEMScalarCoefficientName>("viscosity") = mu;
      vvol.set<MFEMScalarCoefficientName>("thermal_conductivity") = k;
      problem.addKernel("MFEMCNSViscousKernel", _name + "_visc_vol", vvol);

      auto vface = _factory.getValidParams("MFEMCNSViscousDGKernel");
      vface.set<VariableName>("variable") = u_name;
      vface.set<mfem::real_t>("gamma") = gamma;
      vface.set<mfem::real_t>("R") = R;
      vface.set<MFEMScalarCoefficientName>("viscosity") = mu;
      vface.set<MFEMScalarCoefficientName>("thermal_conductivity") = k;
      problem.addKernel("MFEMCNSViscousDGKernel", _name + "_visc_face", vface);
    }

    if (getParam<bool>("shock_capturing"))
    {
      auto sc = _factory.getValidParams("MFEMCNSShockCapturingKernel");
      sc.set<VariableName>("variable") = u_name;
      sc.set<mfem::real_t>("gamma") = gamma;
      problem.addKernel("MFEMCNSShockCapturingKernel", _name + "_shock_capturing", sc);
    }

    if (getParam<bool>("transient"))
    {
      auto td = _factory.getValidParams("MFEMCNSTimeDerivativeKernel");
      td.set<VariableName>("variable") = u_name;
      td.set<VariableName>("trial_variable") = "d" + u_name + "_dt";
      problem.addKernel("MFEMCNSTimeDerivativeKernel", _name + "_time_deriv", td);
    }
  }
  else if (_current_task == "add_bc")
  {
    const auto gamma = getParam<mfem::real_t>("gamma");
    const auto R = getParam<mfem::real_t>("R");

    const auto & slip = getParam<std::vector<BoundaryName>>("slip_wall_boundaries");
    if (!slip.empty())
    {
      auto bc = _factory.getValidParams("MFEMCNSBoundaryBC");
      bc.set<VariableName>("variable") = u_name;
      bc.set<std::vector<BoundaryName>>("boundary") = slip;
      bc.set<mfem::real_t>("gamma") = gamma;
      bc.set<mfem::real_t>("R") = R;
      bc.set<MooseEnum>("flux") = getParam<MooseEnum>("flux");
      bc.set<MooseEnum>("bc_type") = "slip_wall";
      problem.addBoundaryCondition("MFEMCNSBoundaryBC", _name + "_slip_wall", bc);
    }

    const auto & out = getParam<std::vector<BoundaryName>>("supersonic_outlet_boundaries");
    if (!out.empty())
    {
      auto bc = _factory.getValidParams("MFEMCNSBoundaryBC");
      bc.set<VariableName>("variable") = u_name;
      bc.set<std::vector<BoundaryName>>("boundary") = out;
      bc.set<mfem::real_t>("gamma") = gamma;
      bc.set<mfem::real_t>("R") = R;
      bc.set<MooseEnum>("flux") = getParam<MooseEnum>("flux");
      bc.set<MooseEnum>("bc_type") = "supersonic_outlet";
      problem.addBoundaryCondition("MFEMCNSBoundaryBC", _name + "_supersonic_outlet", bc);
    }
  }
}

#endif
