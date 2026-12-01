//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSInflowBC.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSInflowBC);

InputParameters
MFEMINSInflowBC::validParams()
{
  InputParameters params = MFEMEssentialBC::validParams();
  params.addClassDescription("Applies a prescribed velocity Dirichlet boundary condition to H1 "
                             "vector or RT H(div) velocity variables.");
  params.addRequiredParam<MFEMVectorCoefficientName>(
      "velocity", "Prescribed boundary velocity vector coefficient.");
  return params;
}

MFEMINSInflowBC::MFEMINSInflowBC(const InputParameters & parameters)
  : MFEMEssentialBC(parameters), _velocity(getVectorCoefficient("velocity"))
{
}

void
MFEMINSInflowBC::ApplyBC(mfem::GridFunction & gridfunc)
{
  if (dynamic_cast<const mfem::RT_FECollection *>(gridfunc.FESpace()->FEColl()))
    gridfunc.ProjectBdrCoefficientNormal(_velocity, getBoundaryMarkers());
  else
    gridfunc.ProjectBdrCoefficient(_velocity, getBoundaryMarkers());
}

#endif
