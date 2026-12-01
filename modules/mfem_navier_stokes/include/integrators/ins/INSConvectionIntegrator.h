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

#include "libmesh/ignore_warnings.h"
#include "mfem.hpp"
#include "libmesh/restore_warnings.h"

namespace Moose::MFEM
{

/**
 * NonlinearFormIntegrator for incompressible Navier-Stokes convective acceleration:
 *   R(u; v) = \int_\Omega \rho ((u \cdot \nabla) u) \cdot v \, d\Omega
 * with exact analytical element Jacobian:
 *   J(u; \delta u, v) = \int_\Omega \rho [ ((\delta u \cdot \nabla) u) \cdot v
 *                                        + ((u \cdot \nabla) \delta u) \cdot v ] d\Omega.
 */
class INSConvectionIntegrator : public mfem::NonlinearFormIntegrator
{
public:
  explicit INSConvectionIntegrator(mfem::Coefficient & density) : _rho(density) {}

  void AssembleElementVector(const mfem::FiniteElement & el,
                             mfem::ElementTransformation & Tr,
                             const mfem::Vector & elfun,
                             mfem::Vector & elvect) override;

  void AssembleElementGrad(const mfem::FiniteElement & el,
                           mfem::ElementTransformation & Tr,
                           const mfem::Vector & elfun,
                           mfem::DenseMatrix & elmat) override;

private:
  mfem::Coefficient & _rho;
  mfem::Vector _shape;
  mfem::DenseMatrix _dshape;
};

} // namespace Moose::MFEM

#endif
