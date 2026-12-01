//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSOutflowBC.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSOutflowBC);

InputParameters
MFEMINSOutflowBC::validParams()
{
  InputParameters params = MFEMIntegratedBC::validParams();
  params.addClassDescription("Applies an outflow/open boundary condition imposing outlet pressure "
                             "$p_{\\text{out}}$ as a normal traction $-p_{\\text{out}} \\vec n$.");
  params.addParam<MFEMScalarCoefficientName>(
      "pressure", "0.0", "Prescribed outlet pressure scalar coefficient.");
  return params;
}

MFEMINSOutflowBC::MFEMINSOutflowBC(const InputParameters & parameters)
  : MFEMIntegratedBC(parameters),
    _p_out(getScalarCoefficient("pressure")),
    _neg_p_out(-1.0, _p_out)
{
}

mfem::LinearFormIntegrator *
MFEMINSOutflowBC::createLFIntegrator()
{
  return new mfem::BoundaryNormalLFIntegrator(_neg_p_out);
}

#endif
