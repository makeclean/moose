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

#include "CNSFluxUtils.h"

namespace Moose::MFEM::CNS
{

/**
 * DG volume nonlinear integrator for compressible Euler inviscid flux:
 *   R(U; V) = -\int_\Omega F(U) : \nabla V \, d\Omega
 * with exact analytical Jacobian -\int_\Omega (A_d(U) \delta U) \cdot \partial_d V \, d\Omega.
 */
class CNSEulerVolumeIntegrator : public mfem::NonlinearFormIntegrator
{
public:
  explicit CNSEulerVolumeIntegrator(mfem::real_t gamma) : _gamma(gamma) {}

  void AssembleElementVector(const mfem::FiniteElement & el,
                             mfem::ElementTransformation & Tr,
                             const mfem::Vector & elfun,
                             mfem::Vector & elvect) override;

  void AssembleElementGrad(const mfem::FiniteElement & el,
                           mfem::ElementTransformation & Tr,
                           const mfem::Vector & elfun,
                           mfem::DenseMatrix & elmat) override;

private:
  const mfem::real_t _gamma;
};

/**
 * DG interior-face nonlinear integrator for compressible Euler Riemann fluxes (Rusanov/HLLC/Roe):
 *   R_F(U; V) = \int_F F*(U_L, U_R, n) \cdot (V_L - V_R) \, dF
 * with exact/consistent face Jacobian.
 */
class CNSEulerFaceFluxIntegrator : public mfem::NonlinearFormIntegrator
{
public:
  CNSEulerFaceFluxIntegrator(mfem::real_t gamma, RiemannFluxType flux_type)
    : _gamma(gamma), _flux_type(flux_type)
  {
  }

  void AssembleFaceVector(const mfem::FiniteElement & el1,
                          const mfem::FiniteElement & el2,
                          mfem::FaceElementTransformations & Tr,
                          const mfem::Vector & elfun,
                          mfem::Vector & elvect) override;

  void AssembleFaceGrad(const mfem::FiniteElement & el1,
                        const mfem::FiniteElement & el2,
                        mfem::FaceElementTransformations & Tr,
                        const mfem::Vector & elfun,
                        mfem::DenseMatrix & elmat) override;

private:
  const mfem::real_t _gamma;
  const RiemannFluxType _flux_type;
};

/**
 * DG volume nonlinear integrator for compressible Navier-Stokes viscous stress and Fourier heat
 * conduction:
 *   R_v(U; V) = +\int_\Omega F_v(U, \nabla U) : \nabla V \, d\Omega.
 */
class CNSViscousVolumeIntegrator : public mfem::NonlinearFormIntegrator
{
public:
  CNSViscousVolumeIntegrator(mfem::real_t gamma,
                             mfem::real_t R,
                             mfem::Coefficient & viscosity,
                             mfem::Coefficient & thermal_conductivity)
    : _gamma(gamma), _R(R), _mu(viscosity), _k(thermal_conductivity)
  {
  }

  void AssembleElementVector(const mfem::FiniteElement & el,
                             mfem::ElementTransformation & Tr,
                             const mfem::Vector & elfun,
                             mfem::Vector & elvect) override;

  void AssembleElementGrad(const mfem::FiniteElement & el,
                           mfem::ElementTransformation & Tr,
                           const mfem::Vector & elfun,
                           mfem::DenseMatrix & elmat) override;

private:
  const mfem::real_t _gamma;
  const mfem::real_t _R;
  mfem::Coefficient & _mu;
  mfem::Coefficient & _k;
};

/**
 * DG interior-face SIPG viscous flux integrator:
 *   R_vF(U; V) = \int_F ( -{F_v(U, \nabla U) \cdot n} \cdot [V]
 *                         + (\sigma \mu / h_F) [U] \cdot [V] ) dF.
 */
class CNSViscousFaceIntegrator : public mfem::NonlinearFormIntegrator
{
public:
  CNSViscousFaceIntegrator(mfem::real_t gamma,
                           mfem::real_t R,
                           mfem::Coefficient & viscosity,
                           mfem::Coefficient & thermal_conductivity,
                           mfem::real_t sigma)
    : _gamma(gamma), _R(R), _mu(viscosity), _k(thermal_conductivity), _sigma(sigma)
  {
  }

  void AssembleFaceVector(const mfem::FiniteElement & el1,
                          const mfem::FiniteElement & el2,
                          mfem::FaceElementTransformations & Tr,
                          const mfem::Vector & elfun,
                          mfem::Vector & elvect) override;

  void AssembleFaceGrad(const mfem::FiniteElement & el1,
                        const mfem::FiniteElement & el2,
                        mfem::FaceElementTransformations & Tr,
                        const mfem::Vector & elfun,
                        mfem::DenseMatrix & elmat) override;

private:
  const mfem::real_t _gamma;
  const mfem::real_t _R;
  mfem::Coefficient & _mu;
  mfem::Coefficient & _k;
  const mfem::real_t _sigma;
};

/**
 * Element-wise shock-capturing artificial viscosity integrator (Persson-Peraire smoothness sensor):
 *   R_sc(U; V) = \int_\Omega \epsilon_e(U) \nabla U : \nabla V \, d\Omega.
 */
class CNSShockCapturingIntegrator : public mfem::NonlinearFormIntegrator
{
public:
  CNSShockCapturingIntegrator(mfem::real_t gamma,
                              mfem::real_t epsilon_scale,
                              mfem::real_t kappa = 2.0,
                              mfem::real_t s0_offset = 0.0)
    : _gamma(gamma), _eps_scale(epsilon_scale), _kappa(kappa), _s0_offset(s0_offset)
  {
  }

  void AssembleElementVector(const mfem::FiniteElement & el,
                             mfem::ElementTransformation & Tr,
                             const mfem::Vector & elfun,
                             mfem::Vector & elvect) override;

  void AssembleElementGrad(const mfem::FiniteElement & el,
                           mfem::ElementTransformation & Tr,
                           const mfem::Vector & elfun,
                           mfem::DenseMatrix & elmat) override;

private:
  mfem::real_t computeArtificialViscosity(const mfem::FiniteElement & el,
                                          mfem::ElementTransformation & Tr,
                                          const mfem::Vector & elfun) const;

  const mfem::real_t _gamma;
  const mfem::real_t _eps_scale;
  const mfem::real_t _kappa;
  const mfem::real_t _s0_offset;
};

/**
 * DG boundary-face nonlinear integrator for compressible boundary conditions:
 *   R_bdr(U; V) = \int_F F*(U_L, U_R(U_L, n), n) \cdot V_L \, dF
 * (plus optional viscous wall flux when viscous_wall is enabled).
 */
class CNSBoundaryFaceIntegrator : public mfem::NonlinearFormIntegrator
{
public:
  CNSBoundaryFaceIntegrator(mfem::real_t gamma,
                            mfem::real_t R,
                            RiemannFluxType flux_type,
                            BoundaryType bc_type,
                            const mfem::Vector & U_inf,
                            mfem::real_t p_out,
                            mfem::real_t T_wall)
    : _gamma(gamma),
      _R(R),
      _flux_type(flux_type),
      _bc_type(bc_type),
      _U_inf(U_inf),
      _p_out(p_out),
      _T_wall(T_wall)
  {
  }

  void AssembleFaceVector(const mfem::FiniteElement & el1,
                          const mfem::FiniteElement & el2,
                          mfem::FaceElementTransformations & Tr,
                          const mfem::Vector & elfun,
                          mfem::Vector & elvect) override;

  void AssembleFaceGrad(const mfem::FiniteElement & el1,
                        const mfem::FiniteElement & el2,
                        mfem::FaceElementTransformations & Tr,
                        const mfem::Vector & elfun,
                        mfem::DenseMatrix & elmat) override;

private:
  const mfem::real_t _gamma;
  const mfem::real_t _R;
  const RiemannFluxType _flux_type;
  const BoundaryType _bc_type;
  const mfem::Vector _U_inf;
  const mfem::real_t _p_out;
  const mfem::real_t _T_wall;
};

} // namespace Moose::MFEM::CNS

#endif
