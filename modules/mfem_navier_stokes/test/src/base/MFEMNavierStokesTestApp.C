//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "MFEMNavierStokesTestApp.h"
#include "Moose.h"
#include "AppFactory.h"
#include "MooseSyntax.h"

InputParameters
MFEMNavierStokesTestApp::validParams()
{
  InputParameters params = MFEMNavierStokesApp::validParams();
  return params;
}

registerKnownLabel("MFEMNavierStokesTestApp");

MFEMNavierStokesTestApp::MFEMNavierStokesTestApp(const InputParameters & parameters)
  : MFEMNavierStokesApp(parameters)
{
  MFEMNavierStokesTestApp::registerAll(
      _factory, _action_factory, _syntax, getParam<bool>("allow_test_objects"));
}

void
MFEMNavierStokesTestApp::registerAll(Factory & f,
                                     ActionFactory & af,
                                     Syntax & s,
                                     bool use_test_objs)
{
  MFEMNavierStokesApp::registerAll(f, af, s);
  if (use_test_objs)
  {
    Registry::registerObjectsTo(f, {"MFEMNavierStokesTestApp"});
    Registry::registerActionsTo(af, {"MFEMNavierStokesTestApp"});
  }
}

void
MFEMNavierStokesTestApp::registerApps()
{
  MFEMNavierStokesApp::registerApps();
  registerApp(MFEMNavierStokesTestApp);
}

extern "C" void
MFEMNavierStokesTestApp__registerAll(Factory & f, ActionFactory & af, Syntax & s)
{
  MFEMNavierStokesTestApp::registerAll(f, af, s);
}

extern "C" void
MFEMNavierStokesTestApp__registerApps()
{
  MFEMNavierStokesTestApp::registerApps();
}
