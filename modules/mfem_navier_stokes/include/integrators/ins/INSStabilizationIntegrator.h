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
 * BlockNonlinearFormIntegrator implementing coupled SUPG, PSPG, and LSIC (grad-div) stabilization
 * for equal-order (e.g., P1-P1 / Q1-Q1) incompressible Navier-Stokes formulations, with exact
 * analytical element Jacobians across (u, u), (u, p), (p, u), and (p, p) blocks.
 */
class INSStabilizationIntegrator : public mfem::BlockNonlinearFormIntegrator
{
public:
  INSStabilizationIntegrator(int u_block,
                             int p_block,
                             mfem::Coefficient & density,
                             mfem::Coefficient & viscosity,
                             bool enable_supg,
                             bool enable_pspg,
                             mfem::real_t lsic_scale,
                             mfem::real_t tau_scale = 1.0)
    : _u_block(u_block),
      _p_block(p_block),
      _rho(density),
      _mu(viscosity),
      _enable_supg(enable_supg),
      _enable_pspg(enable_pspg),
      _lsic_scale(lsic_scale),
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
  const int _p_block;
  mfem::Coefficient & _rho;
  mfem::Coefficient & _mu;
  const bool _enable_supg;
  const bool _enable_pspg;
  const mfem::real_t _lsic_scale;
  const mfem::real_t _tau_scale;
};

} // namespace Moose::MFEM

#endif
