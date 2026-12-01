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

namespace Moose::MFEM::CNS
{

enum class RiemannFluxType
{
  RUSANOV,
  HLLC,
  ROE
};

enum class BoundaryType
{
  SUPERSONIC_INLET,
  SUPERSONIC_OUTLET,
  SUBSONIC_INLET,
  SUBSONIC_OUTLET,
  SLIP_WALL,
  NOSLIP_ADIABATIC_WALL,
  NOSLIP_ISOTHERMAL_WALL
};

/// Compute ideal-gas pressure p = (gamma - 1) * (rhoE - 0.5 * |rhou|^2 / rho).
mfem::real_t computePressure(const mfem::Vector & U, int dim, mfem::real_t gamma);

/// Compute ideal-gas sound speed c = sqrt(gamma * p / rho).
mfem::real_t computeSoundSpeed(const mfem::Vector & U, int dim, mfem::real_t gamma);

/// Compute ideal-gas temperature T = p / (rho * R).
mfem::real_t computeTemperature(const mfem::Vector & U, int dim, mfem::real_t gamma, mfem::real_t R);

/// Compute physical Euler flux matrix F(U) of size (dim + 2) x dim.
void computeEulerFlux(const mfem::Vector & U, int dim, mfem::real_t gamma, mfem::DenseMatrix & F);

/// Compute exact analytical Euler flux Jacobian dF_dir/dU of size (dim + 2) x (dim + 2).
void computeEulerFluxJacobian(
    const mfem::Vector & U, int dir, int dim, mfem::real_t gamma, mfem::DenseMatrix & A);

/// Compute normal Euler flux F_n(U) = F(U) * n of size (dim + 2).
void computeNormalEulerFlux(const mfem::Vector & U,
                            const mfem::Vector & normal,
                            int dim,
                            mfem::real_t gamma,
                            mfem::Vector & Fn);

/// Evaluate numerical Riemann flux F*(U_L, U_R, n) using Rusanov, HLLC, or Roe.
void computeRiemannFlux(const mfem::Vector & U_L,
                        const mfem::Vector & U_R,
                        const mfem::Vector & normal,
                        int dim,
                        mfem::real_t gamma,
                        RiemannFluxType flux_type,
                        mfem::Vector & Fstar);

/// Compute viscous + Fourier heat-flux matrix F_v(U, gradU) of size (dim + 2) x dim.
/// gradU has size (dim + 2) x dim where row c is grad(U_c).
void computeViscousFlux(const mfem::Vector & U,
                        const mfem::DenseMatrix & gradU,
                        int dim,
                        mfem::real_t gamma,
                        mfem::real_t R,
                        mfem::real_t mu,
                        mfem::real_t k,
                        mfem::DenseMatrix & Fv);

/// Construct boundary ghost state U_R from interior state U_L, outward unit normal n, and BC data.
void computeBoundaryGhostState(const mfem::Vector & U_L,
                               const mfem::Vector & normal,
                               int dim,
                               mfem::real_t gamma,
                               mfem::real_t R,
                               BoundaryType bc_type,
                               const mfem::Vector & U_inf,
                               mfem::real_t p_out,
                               mfem::real_t T_wall,
                               mfem::Vector & U_R);

} // namespace Moose::MFEM::CNS

#endif
