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
 * BlockNonlinearFormIntegrator implementing SUPG stabilization of the advection-diffusion energy
 * equation:
 *   \int_\Omega \tau r_T (u \cdot \nabla w),  r_T = \rho c_p (u \cdot \nabla T) - k \nabla^2 T.
 * The conduction term is evaluated with FiniteElement::CalcPhysLaplacian, so the temperature space
 * must be H1. Exact analytical element Jacobians are assembled for the (T, T) and (T, u) blocks.
 */
class INSEnergyStabilizationIntegrator : public mfem::BlockNonlinearFormIntegrator
{
public:
  INSEnergyStabilizationIntegrator(int u_block,
                                   int T_block,
                                   mfem::Coefficient & density,
                                   mfem::Coefficient & specific_heat,
                                   mfem::Coefficient & thermal_conductivity,
                                   mfem::real_t tau_scale = 1.0)
    : _u_block(u_block),
      _T_block(T_block),
      _rho(density),
      _cp(specific_heat),
      _k(thermal_conductivity),
      _tau_scale(tau_scale)
  {
  }

  void AssembleElementVector(const mfem::Array<const mfem::FiniteElement *> & el,
                             mfem::ElementTransformation & Tr,
                             const mfem::Array<const mfem::Vector *> & elfun,
                             const mfem::Array<mfem::Vector *> & elvect) override;

  void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement *> & el,
                           mfem::ElementTransformation & Tr,
                           const mfem::Array<const mfem::Vector *> & elfun,
                           const mfem::Array2D<mfem::DenseMatrix *> & elmats) override;

private:
  const int _u_block;
  const int _T_block;
  mfem::Coefficient & _rho;
  mfem::Coefficient & _cp;
  mfem::Coefficient & _k;
  const mfem::real_t _tau_scale;
};

} // namespace Moose::MFEM

#endif
