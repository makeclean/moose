//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSTractionBC.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSTractionBC);

InputParameters
MFEMINSTractionBC::validParams()
{
  InputParameters params = MFEMIntegratedBC::validParams();
  params.addClassDescription("Applies a prescribed boundary traction vector $\\vec t$ via the "
                             "linear form integrator $\\int_\\Gamma \\vec t \\cdot \\vec v \\, d\\Gamma$.");
  params.addRequiredParam<MFEMVectorCoefficientName>(
      "traction", "Prescribed boundary traction vector coefficient.");
  return params;
}

MFEMINSTractionBC::MFEMINSTractionBC(const InputParameters & parameters)
  : MFEMIntegratedBC(parameters), _traction(getVectorCoefficient("traction"))
{
}

mfem::LinearFormIntegrator *
MFEMINSTractionBC::createLFIntegrator()
{
  return new mfem::VectorBoundaryLFIntegrator(_traction);
}

#endif
