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

#include "MFEMInitialCondition.h"

/**
 * Initial condition for a compressible conservative-state variable U = (rho, rho*u..., rho*E)
 * of dimension (dim + 2).
 */
class MFEMCNSInitialCondition : public MFEMInitialCondition
{
public:
  static InputParameters validParams();

  MFEMCNSInitialCondition(const InputParameters & parameters);

  void execute() override;

protected:
  mfem::Vector _state;
};

#endif
