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
 * Outflow / open pressure boundary condition imposing normal stress -p_out * n on \Gamma:
 *   RHS += -\int_\Gamma p_out (v \cdot n) \, d\Gamma.
 */
class MFEMINSOutflowBC : public MFEMIntegratedBC
{
public:
  static InputParameters validParams();

  MFEMINSOutflowBC(const InputParameters & parameters);

  mfem::LinearFormIntegrator * createLFIntegrator() override;

protected:
  mfem::Coefficient & _p_out;
  mfem::ProductCoefficient _neg_p_out;
};

#endif
