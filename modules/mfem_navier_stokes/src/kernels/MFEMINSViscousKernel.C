//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSViscousKernel.h"
#include "INSTractionViscousIntegrator.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSViscousKernel);

InputParameters
MFEMINSViscousKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the incompressible viscous stress bilinear form integrator in "
                             "either Laplace or traction (symmetric gradient) form.");
  params.addParam<MFEMScalarCoefficientName>(
      "viscosity", "1.0", "Dynamic viscosity scalar coefficient.");
  MooseEnum forms("laplace traction", "laplace");
  params.addParam<MooseEnum>("form", forms, "Viscous stress formulation ('laplace' or 'traction').");
  return params;
}

MFEMINSViscousKernel::MFEMINSViscousKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _mu(getScalarCoefficient("viscosity")),
    _traction_form(getParam<MooseEnum>("form") == "traction")
{
}

mfem::BilinearFormIntegrator *
MFEMINSViscousKernel::createBFIntegrator()
{
  if (_traction_form)
    return new Moose::MFEM::INSTractionViscousIntegrator(_mu);
  return new mfem::VectorDiffusionIntegrator(_mu);
}

#endif
