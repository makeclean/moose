//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSNoSlipBC.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSNoSlipBC);

InputParameters
MFEMINSNoSlipBC::validParams()
{
  InputParameters params = MFEMEssentialBC::validParams();
  params.addClassDescription("Applies a homogeneous no-slip velocity boundary condition ($u = 0$) "
                             "to H1 vector or RT H(div) velocity variables.");
  return params;
}

MFEMINSNoSlipBC::MFEMINSNoSlipBC(const InputParameters & parameters) : MFEMEssentialBC(parameters)
{
}

void
MFEMINSNoSlipBC::ApplyBC(mfem::GridFunction & gridfunc)
{
  const int vdim = gridfunc.FESpace()->GetVDim();
  const int sdim = gridfunc.FESpace()->GetMesh()->SpaceDimension();
  mfem::Vector zero(vdim > 1 ? vdim : sdim);
  zero = 0.0;
  mfem::VectorConstantCoefficient zero_coef(zero);

  if (dynamic_cast<const mfem::RT_FECollection *>(gridfunc.FESpace()->FEColl()))
    gridfunc.ProjectBdrCoefficientNormal(zero_coef, getBoundaryMarkers());
  else
    gridfunc.ProjectBdrCoefficient(zero_coef, getBoundaryMarkers());
}

#endif
