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
 * Symmetry / free-slip boundary condition weakly enforcing u \cdot n = 0 via normal penalty:
 *   \int_\Gamma \gamma (u \cdot n)(v \cdot n) \, d\Gamma.
 */
class MFEMINSSymmetryBC : public MFEMIntegratedBC
{
public:
  static InputParameters validParams();

  MFEMINSSymmetryBC(const InputParameters & parameters);

  mfem::BilinearFormIntegrator * createBFIntegrator() override;
  bool isDGBC() const override { return true; }

protected:
  const mfem::real_t _penalty;
};

#endif
