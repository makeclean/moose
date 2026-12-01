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

#include "MFEMMixedBilinearFormKernel.h"

/**
 * Incompressible pressure gradient kernel in momentum equation:
 *   -(p, \nabla \cdot v)_\Omega   (when integrate_p_by_parts = true)
 *   (\nabla p, v)_\Omega          (when integrate_p_by_parts = false)
 */
class MFEMINSGradPressureKernel : public MFEMMixedBilinearFormKernel
{
public:
  static InputParameters validParams();

  MFEMINSGradPressureKernel(const InputParameters & parameters);

  mfem::BilinearFormIntegrator * createMBFIntegrator() override;

protected:
  const bool _integrate_p_by_parts;
  mfem::ConstantCoefficient _neg_one;
  mfem::ConstantCoefficient _pos_one;
};

#endif
