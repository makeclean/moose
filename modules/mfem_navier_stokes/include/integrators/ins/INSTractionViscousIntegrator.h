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
 * BilinearFormIntegrator for the incompressible viscous stress tensor in traction (symmetric
 * gradient) form:
 *   a(u, v) = \int_\Omega \mu (\nabla u + (\nabla u)^T) : \nabla v \, d\Omega
 *           = \int_\Omega 2 \mu \varepsilon(u) : \varepsilon(v) \, d\Omega.
 */
class INSTractionViscousIntegrator : public mfem::BilinearFormIntegrator
{
public:
  explicit INSTractionViscousIntegrator(mfem::Coefficient & viscosity) : _mu(viscosity) {}

  void AssembleElementMatrix(const mfem::FiniteElement & el,
                             mfem::ElementTransformation & Trans,
                             mfem::DenseMatrix & elmat) override;

private:
  mfem::Coefficient & _mu;
  mfem::DenseMatrix _dshape;
};

} // namespace Moose::MFEM

#endif
