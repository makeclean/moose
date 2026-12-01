//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#pragma once

#include "MFEMIntegratedBC.h"

/**
 * Weak Nitsche Dirichlet boundary condition for H(div) (RT) and DG (L2) velocity spaces.
 */
class MFEMINSHDivNitscheBC : public MFEMIntegratedBC
{
public:
  static InputParameters validParams();

  MFEMINSHDivNitscheBC(const InputParameters & parameters);

  mfem::BilinearFormIntegrator * createBFIntegrator() override;
  mfem::LinearFormIntegrator * createLFIntegrator() override;
  bool isDGBC() const override { return true; }

protected:
  mfem::Coefficient & _mu;
  mfem::VectorCoefficient & _velocity;
  const mfem::real_t _sigma;
};

#endif
