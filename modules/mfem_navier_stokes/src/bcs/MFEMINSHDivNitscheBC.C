//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSHDivNitscheBC.h"
#include "INSCoupledIntegrators.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSHDivNitscheBC);

InputParameters
MFEMINSHDivNitscheBC::validParams()
{
  InputParameters params = MFEMIntegratedBC::validParams();
  params.addClassDescription("Weakly imposes a prescribed velocity on boundary faces via Nitsche's "
                             "method for H(div) (RT) and DG (L2) velocity spaces.");
  params.addParam<MFEMScalarCoefficientName>(
      "viscosity", "1.0", "Dynamic viscosity scalar coefficient.");
  params.addRequiredParam<MFEMVectorCoefficientName>(
      "velocity", "Prescribed boundary velocity vector coefficient.");
  params.addParam<mfem::real_t>(
      "sigma", 20.0, "Nitsche penalty parameter sigma > 0.");
  return params;
}

MFEMINSHDivNitscheBC::MFEMINSHDivNitscheBC(const InputParameters & parameters)
  : MFEMIntegratedBC(parameters),
    _mu(getScalarCoefficient("viscosity")),
    _velocity(getVectorCoefficient("velocity")),
    _sigma(getParam<mfem::real_t>("sigma"))
{
}

mfem::BilinearFormIntegrator *
MFEMINSHDivNitscheBC::createBFIntegrator()
{
  return new Moose::MFEM::INSHDivViscousDGIntegrator(_mu, _sigma);
}

mfem::LinearFormIntegrator *
MFEMINSHDivNitscheBC::createLFIntegrator()
{
  return new Moose::MFEM::INSHDivNitscheLFIntegrator(_mu, _velocity, _sigma);
}

#endif
