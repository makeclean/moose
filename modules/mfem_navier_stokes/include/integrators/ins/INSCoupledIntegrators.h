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
 * Symmetric Interior Penalty Galerkin (SIPG) face integrator for viscous diffusion on H(div) (RT)
 * or DG (L2) vector velocity spaces:
 *   a_F(u, v) = \int_F ( -{\mu \nabla u \cdot n} \cdot [v]
 *                        - {\mu \nabla v \cdot n} \cdot [u]
 *                        + (\sigma \mu / h_F) [u] \cdot [v] ) dF.
 * Handles both interior faces (el2 != nullptr) and Nitsche Dirichlet boundary faces (el2 == nullptr).
 */
class INSHDivViscousDGIntegrator : public mfem::BilinearFormIntegrator
{
public:
  INSHDivViscousDGIntegrator(mfem::Coefficient & viscosity, mfem::real_t sigma)
    : _mu(viscosity), _sigma(sigma)
  {
  }

  void AssembleFaceMatrix(const mfem::FiniteElement & el1,
                          const mfem::FiniteElement & el2,
                          mfem::FaceElementTransformations & Trans,
                          mfem::DenseMatrix & elmat) override;

private:
  mfem::Coefficient & _mu;
  const mfem::real_t _sigma;
};

/**
 * LinearFormIntegrator for Nitsche weak imposition of prescribed tangential/full velocity u_D on
 * boundary faces for H(div) (RT) or DG (L2) velocity spaces:
 *   l_F(v) = \int_F ( -(\mu \nabla v \cdot n) \cdot u_D + (\sigma \mu / h_F) u_D \cdot v ) dF.
 */
class INSHDivNitscheLFIntegrator : public mfem::LinearFormIntegrator
{
public:
  INSHDivNitscheLFIntegrator(mfem::Coefficient & viscosity,
                             mfem::VectorCoefficient & velocity_bc,
                             mfem::real_t sigma)
    : _mu(viscosity), _u_bc(velocity_bc), _sigma(sigma)
  {
  }

  void AssembleRHSElementVect(const mfem::FiniteElement & el,
                              mfem::ElementTransformation & Tr,
                              mfem::Vector & elvect) override;

  void AssembleRHSElementVect(const mfem::FiniteElement & el,
                              mfem::FaceElementTransformations & Tr,
                              mfem::Vector & elvect) override;

private:
  mfem::Coefficient & _mu;
  mfem::VectorCoefficient & _u_bc;
  const mfem::real_t _sigma;
};

/**
 * BlockNonlinearFormIntegrator for coupled energy / passive scalar advection:
 *   R_T(u, T; w) = \int_\Omega \rho c_p (u \cdot \nabla T) w \, d\Omega
 * with exact (T, T) and (T, u) element Jacobians.
 */
class INSEnergyAdvectionIntegrator : public mfem::BlockNonlinearFormIntegrator
{
public:
  INSEnergyAdvectionIntegrator(int u_block,
                               int T_block,
                               mfem::Coefficient & density,
                               mfem::Coefficient & cp)
    : _u_block(u_block), _T_block(T_block), _rho(density), _cp(cp)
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
};

/**
 * BlockNonlinearFormIntegrator for Boussinesq buoyancy force in the momentum equation:
 *   R_u(T; v) = \int_\Omega \rho_0 \beta (T - T_ref) (g \cdot v) \, d\Omega
 * (LHS form, corresponding to RHS force -\rho_0 \beta (T - T_ref) g),
 * with exact (u, T) element Jacobian.
 */
class INSBoussinesqIntegrator : public mfem::BlockNonlinearFormIntegrator
{
public:
  INSBoussinesqIntegrator(int u_block,
                          int T_block,
                          mfem::Coefficient & rho0,
                          mfem::Coefficient & alpha,
                          mfem::Coefficient & T_ref,
                          mfem::VectorCoefficient & gravity)
    : _u_block(u_block),
      _T_block(T_block),
      _rho0(rho0),
      _alpha(alpha),
      _T_ref(T_ref),
      _gravity(gravity)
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
  mfem::Coefficient & _rho0;
  mfem::Coefficient & _alpha;
  mfem::Coefficient & _T_ref;
  mfem::VectorCoefficient & _gravity;
};

} // namespace Moose::MFEM

#endif
