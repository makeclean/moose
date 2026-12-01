//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "MFEMNavierStokesUnitApp.h"
#include "Moose.h"
#include "AppFactory.h"
#include "MooseSyntax.h"

InputParameters
MFEMNavierStokesUnitApp::validParams()
{
  InputParameters params = MFEMNavierStokesApp::validParams();
  return params;
}

registerKnownLabel("MFEMNavierStokesUnitApp");

MFEMNavierStokesUnitApp::MFEMNavierStokesUnitApp(const InputParameters & parameters)
  : MFEMNavierStokesApp(parameters)
{
  MFEMNavierStokesUnitApp::registerAll(_factory, _action_factory, _syntax);
}

void
MFEMNavierStokesUnitApp::registerAll(Factory & f, ActionFactory & af, Syntax & s)
{
  MFEMNavierStokesApp::registerAll(f, af, s);
  Registry::registerObjectsTo(f, {"MFEMNavierStokesUnitApp"});
  Registry::registerActionsTo(af, {"MFEMNavierStokesUnitApp"});
}

void
MFEMNavierStokesUnitApp::registerApps()
{
  MFEMNavierStokesApp::registerApps();
  registerApp(MFEMNavierStokesUnitApp);
}
