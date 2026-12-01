//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "MFEMNavierStokesApp.h"
#include "FluidPropertiesApp.h"
#include "HeatTransferApp.h"
#include "Moose.h"
#include "AppFactory.h"
#include "MooseSyntax.h"

InputParameters
MFEMNavierStokesApp::validParams()
{
  InputParameters params = MooseApp::validParams();
  params.set<bool>("use_legacy_material_output") = false;
  params.set<bool>("use_legacy_initial_residual_evaluation_behavior") = false;
  return params;
}

registerKnownLabel("MFEMNavierStokesApp");

MFEMNavierStokesApp::MFEMNavierStokesApp(const InputParameters & parameters) : MooseApp(parameters)
{
  MFEMNavierStokesApp::registerAll(_factory, _action_factory, _syntax);
}

void
MFEMNavierStokesApp::registerAll(Factory & f, ActionFactory & af, Syntax & syntax)
{
  FluidPropertiesApp::registerAll(f, af, syntax);
  HeatTransferApp::registerAll(f, af, syntax);

  Registry::registerObjectsTo(f, {"MFEMNavierStokesApp"});
  Registry::registerActionsTo(af, {"MFEMNavierStokesApp"});

#ifdef MOOSE_MFEM_ENABLED
  registerSyntax("MFEMINSAction", "Modules/MFEMNavierStokes/Incompressible");
  registerSyntax("MFEMCNSAction", "Modules/MFEMNavierStokes/Compressible");
#endif
}

void
MFEMNavierStokesApp::registerApps()
{
  registerApp(MFEMNavierStokesApp);
  FluidPropertiesApp::registerApps();
  HeatTransferApp::registerApps();
}

extern "C" void
MFEMNavierStokesApp__registerAll(Factory & f, ActionFactory & af, Syntax & s)
{
  MFEMNavierStokesApp::registerAll(f, af, s);
}

extern "C" void
MFEMNavierStokesApp__registerApps()
{
  MFEMNavierStokesApp::registerApps();
}
