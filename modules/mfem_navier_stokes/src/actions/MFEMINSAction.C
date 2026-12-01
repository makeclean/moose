//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSAction.h"
#include "MFEMProblem.h"
#include "Factory.h"

registerMooseAction("MFEMNavierStokesApp", MFEMINSAction, "add_mfem_fespaces");
registerMooseAction("MFEMNavierStokesApp", MFEMINSAction, "add_variable");
registerMooseAction("MFEMNavierStokesApp", MFEMINSAction, "add_kernel");
registerMooseAction("MFEMNavierStokesApp", MFEMINSAction, "add_bc");

InputParameters
MFEMINSAction::validParams()
{
  InputParameters params = Action::validParams();
  params.addClassDescription("Sets up MFEM FE spaces, variables, kernels, and boundary conditions "
                             "for incompressible Stokes / Navier-Stokes.");
  params.addParam<VariableName>("velocity", "velocity", "Velocity vector variable name.");
  params.addParam<VariableName>("pressure", "pressure", "Pressure scalar variable name.");
  MooseEnum pairs("taylor_hood stabilized_p1 hdiv_rt", "taylor_hood");
  params.addParam<MooseEnum>("fe_pair", pairs, "Velocity-pressure FE space pairing.");
  params.addParam<MFEMScalarCoefficientName>("density", "1.0", "Density scalar coefficient.");
  params.addParam<MFEMScalarCoefficientName>("viscosity", "1.0", "Viscosity scalar coefficient.");
  MooseEnum forms("laplace traction", "laplace");
  params.addParam<MooseEnum>("viscous_form", forms, "Viscous stress form ('laplace' or 'traction').");
  params.addParam<bool>("convection", true, "Include nonlinear convective term.");
  params.addParam<bool>("transient", false, "Include momentum time derivative term.");
  params.addParam<mfem::real_t>("lsic_scale", 0.0, "Optional LSIC/grad-div stabilization scale.");
  params.addParam<std::vector<BoundaryName>>(
      "no_slip_boundaries", {}, "Boundaries with homogeneous no-slip velocity.");
  params.addParam<std::vector<BoundaryName>>(
      "outflow_boundaries", {}, "Boundaries with natural zero-pressure outflow.");
  params.addParam<std::vector<BoundaryName>>(
      "symmetry_boundaries", {}, "Boundaries with free-slip / symmetry (u . n = 0).");
  return params;
}

MFEMINSAction::MFEMINSAction(const InputParameters & parameters) : Action(parameters) {}

void
MFEMINSAction::act()
{
  auto & problem = cast_ref<MFEMProblem &>(*_problem);
  const auto & u_name = getParam<VariableName>("velocity");
  const auto & p_name = getParam<VariableName>("pressure");
  const std::string fe_pair = getParam<MooseEnum>("fe_pair");
  const std::string u_fespace = u_name + "_fespace";
  const std::string p_fespace = p_name + "_fespace";

  if (_current_task == "add_mfem_fespaces")
  {
    auto u_params = _factory.getValidParams("MFEMVectorFESpace");
    auto p_params = _factory.getValidParams("MFEMScalarFESpace");

    if (fe_pair == "taylor_hood")
    {
      u_params.set<MooseEnum>("fec_type") = "H1";
      u_params.set<MooseEnum>("fec_order") = "SECOND";
      p_params.set<MooseEnum>("fec_type") = "H1";
      p_params.set<MooseEnum>("fec_order") = "FIRST";
    }
    else if (fe_pair == "stabilized_p1")
    {
      u_params.set<MooseEnum>("fec_type") = "H1";
      u_params.set<MooseEnum>("fec_order") = "FIRST";
      p_params.set<MooseEnum>("fec_type") = "H1";
      p_params.set<MooseEnum>("fec_order") = "FIRST";
    }
    else // hdiv_rt
    {
      u_params.set<MooseEnum>("fec_type") = "RT";
      u_params.set<MooseEnum>("fec_order") = "FIRST";
      p_params.set<MooseEnum>("fec_type") = "L2";
      p_params.set<MooseEnum>("fec_order") = "CONSTANT";
    }

    problem.addFESpace("MFEMVectorFESpace", u_fespace, u_params);
    problem.addFESpace("MFEMScalarFESpace", p_fespace, p_params);
  }
  else if (_current_task == "add_variable")
  {
    auto u_var = _factory.getValidParams("MFEMVariable");
    u_var.set<MFEMFESpaceName>("fespace") = u_fespace;
    if (getParam<bool>("transient"))
      u_var.set<VariableName>("time_derivative") = "d" + u_name + "_dt";
    problem.addVariable("MFEMVariable", u_name, u_var);

    auto p_var = _factory.getValidParams("MFEMVariable");
    p_var.set<MFEMFESpaceName>("fespace") = p_fespace;
    problem.addVariable("MFEMVariable", p_name, p_var);
  }
  else if (_current_task == "add_kernel")
  {
    const auto & rho = getParam<MFEMScalarCoefficientName>("density");
    const auto & mu = getParam<MFEMScalarCoefficientName>("viscosity");

    // Viscous stress
    auto visc = _factory.getValidParams("MFEMINSViscousKernel");
    visc.set<VariableName>("variable") = u_name;
    visc.set<MFEMScalarCoefficientName>("viscosity") = mu;
    visc.set<MooseEnum>("form") = getParam<MooseEnum>("viscous_form");
    problem.addKernel("MFEMINSViscousKernel", _name + "_viscous", visc);

    if (fe_pair == "hdiv_rt")
    {
      auto dg_visc = _factory.getValidParams("MFEMINSHDivViscousDGKernel");
      dg_visc.set<VariableName>("variable") = u_name;
      dg_visc.set<MFEMScalarCoefficientName>("viscosity") = mu;
      problem.addKernel("MFEMINSHDivViscousDGKernel", _name + "_hdiv_viscous_dg", dg_visc);
    }

    // Pressure gradient in momentum
    auto gp = _factory.getValidParams("MFEMINSGradPressureKernel");
    gp.set<VariableName>("variable") = u_name;
    gp.set<VariableName>("trial_variable") = p_name;
    problem.addKernel("MFEMINSGradPressureKernel", _name + "_grad_p", gp);

    // Mass continuity
    auto mass = _factory.getValidParams("MFEMINSMassKernel");
    mass.set<VariableName>("variable") = p_name;
    mass.set<VariableName>("trial_variable") = u_name;
    problem.addKernel("MFEMINSMassKernel", _name + "_mass", mass);

    // Convection
    if (getParam<bool>("convection"))
    {
      auto conv = _factory.getValidParams("MFEMINSConvectionKernel");
      conv.set<VariableName>("variable") = u_name;
      conv.set<MFEMScalarCoefficientName>("density") = rho;
      problem.addKernel("MFEMINSConvectionKernel", _name + "_convection", conv);
    }

    // SUPG/PSPG stabilization for equal-order P1-P1
    if (fe_pair == "stabilized_p1")
    {
      auto stab = _factory.getValidParams("MFEMINSStabilizationKernel");
      stab.set<VariableName>("variable") = u_name;
      stab.set<VariableName>("pressure") = p_name;
      stab.set<MFEMScalarCoefficientName>("density") = rho;
      stab.set<MFEMScalarCoefficientName>("viscosity") = mu;
      stab.set<mfem::real_t>("lsic_scale") = getParam<mfem::real_t>("lsic_scale");
      problem.addKernel("MFEMINSStabilizationKernel", _name + "_stabilization", stab);
    }

    // Transient time derivative
    if (getParam<bool>("transient"))
    {
      auto td = _factory.getValidParams("MFEMINSTimeDerivativeKernel");
      td.set<VariableName>("variable") = u_name;
      td.set<VariableName>("trial_variable") = "d" + u_name + "_dt";
      td.set<MFEMScalarCoefficientName>("density") = rho;
      problem.addKernel("MFEMINSTimeDerivativeKernel", _name + "_time_deriv", td);
    }
  }
  else if (_current_task == "add_bc")
  {
    const auto & no_slip = getParam<std::vector<BoundaryName>>("no_slip_boundaries");
    if (!no_slip.empty())
    {
      auto bc = _factory.getValidParams("MFEMINSNoSlipBC");
      bc.set<VariableName>("variable") = u_name;
      bc.set<std::vector<BoundaryName>>("boundary") = no_slip;
      problem.addBoundaryCondition("MFEMINSNoSlipBC", _name + "_no_slip", bc);
    }

    const auto & outflow = getParam<std::vector<BoundaryName>>("outflow_boundaries");
    if (!outflow.empty())
    {
      auto bc = _factory.getValidParams("MFEMINSOutflowBC");
      bc.set<VariableName>("variable") = u_name;
      bc.set<std::vector<BoundaryName>>("boundary") = outflow;
      problem.addBoundaryCondition("MFEMINSOutflowBC", _name + "_outflow", bc);
    }

    const auto & sym = getParam<std::vector<BoundaryName>>("symmetry_boundaries");
    if (!sym.empty())
    {
      auto bc = _factory.getValidParams("MFEMINSSymmetryBC");
      bc.set<VariableName>("variable") = u_name;
      bc.set<std::vector<BoundaryName>>("boundary") = sym;
      problem.addBoundaryCondition("MFEMINSSymmetryBC", _name + "_symmetry", bc);
    }
  }
}

#endif
