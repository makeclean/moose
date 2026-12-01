//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "CNSFluxUtils.h"
#include "libmesh/int_range.h"
#include <algorithm>
#include <cmath>

using libMesh::make_range;

namespace Moose::MFEM::CNS
{

namespace
{
constexpr mfem::real_t RHO_FLOOR = 1e-12;
constexpr mfem::real_t P_FLOOR = 1e-12;
} // namespace

mfem::real_t
computePressure(const mfem::Vector & U, int dim, mfem::real_t gamma)
{
  const mfem::real_t rho = std::max(U(0), RHO_FLOOR);
  mfem::real_t ke = 0.0;
  for (const auto d : make_range(dim))
    ke += U(1 + d) * U(1 + d);
  ke *= 0.5 / rho;
  return std::max((gamma - 1.0) * (U(1 + dim) - ke), P_FLOOR);
}

mfem::real_t
computeSoundSpeed(const mfem::Vector & U, int dim, mfem::real_t gamma)
{
  const mfem::real_t rho = std::max(U(0), RHO_FLOOR);
  const mfem::real_t p = computePressure(U, dim, gamma);
  return std::sqrt(gamma * p / rho);
}

mfem::real_t
computeTemperature(const mfem::Vector & U, int dim, mfem::real_t gamma, mfem::real_t R)
{
  const mfem::real_t rho = std::max(U(0), RHO_FLOOR);
  return computePressure(U, dim, gamma) / (rho * R);
}

void
computeEulerFlux(const mfem::Vector & U, int dim, mfem::real_t gamma, mfem::DenseMatrix & F)
{
  const int ncomp = dim + 2;
  F.SetSize(ncomp, dim);
  const mfem::real_t rho = std::max(U(0), RHO_FLOOR);
  const mfem::real_t inv_rho = 1.0 / rho;
  const mfem::real_t p = computePressure(U, dim, gamma);
  const mfem::real_t rhoE = U(1 + dim);

  for (const auto d : make_range(dim))
  {
    const mfem::real_t ud = U(1 + d) * inv_rho;
    F(0, d) = U(1 + d);
    for (const auto i : make_range(dim))
      F(1 + i, d) = U(1 + i) * ud + (i == d ? p : 0.0);
    F(1 + dim, d) = (rhoE + p) * ud;
  }
}

void
computeEulerFluxJacobian(
    const mfem::Vector & U, int dir, int dim, mfem::real_t gamma, mfem::DenseMatrix & A)
{
  const int ncomp = dim + 2;
  A.SetSize(ncomp, ncomp);
  A = 0.0;

  const mfem::real_t rho = std::max(U(0), RHO_FLOOR);
  const mfem::real_t inv_rho = 1.0 / rho;
  const mfem::real_t gm1 = gamma - 1.0;

  mfem::real_t u[3] = {0.0, 0.0, 0.0};
  mfem::real_t u2 = 0.0;
  for (const auto d : make_range(dim))
  {
    u[d] = U(1 + d) * inv_rho;
    u2 += u[d] * u[d];
  }
  const mfem::real_t p = computePressure(U, dim, gamma);
  const mfem::real_t H = (U(1 + dim) + p) * inv_rho;
  const mfem::real_t u_dir = u[dir];

  // Row 0: mass flux = rho * u_dir
  A(0, 1 + dir) = 1.0;

  // Momentum rows 1..dim
  for (const auto i : make_range(dim))
  {
    const mfem::real_t delta = (i == dir) ? 1.0 : 0.0;
    A(1 + i, 0) = -u[i] * u_dir + delta * 0.5 * gm1 * u2;
    for (const auto j : make_range(dim))
      A(1 + i, 1 + j) = (i == j ? u_dir : 0.0) + (j == dir ? u[i] : 0.0) - delta * gm1 * u[j];
    A(1 + i, 1 + dim) = delta * gm1;
  }

  // Energy row
  A(1 + dim, 0) = u_dir * (0.5 * gm1 * u2 - H);
  for (const auto j : make_range(dim))
    A(1 + dim, 1 + j) = (j == dir ? H : 0.0) - gm1 * u_dir * u[j];
  A(1 + dim, 1 + dim) = gamma * u_dir;
}

void
computeNormalEulerFlux(const mfem::Vector & U,
                       const mfem::Vector & normal,
                       int dim,
                       mfem::real_t gamma,
                       mfem::Vector & Fn)
{
  const int ncomp = dim + 2;
  Fn.SetSize(ncomp);
  const mfem::real_t rho = std::max(U(0), RHO_FLOOR);
  const mfem::real_t inv_rho = 1.0 / rho;
  const mfem::real_t p = computePressure(U, dim, gamma);

  mfem::real_t un = 0.0;
  for (const auto d : make_range(dim))
    un += U(1 + d) * inv_rho * normal(d);

  Fn(0) = rho * un;
  for (const auto d : make_range(dim))
    Fn(1 + d) = U(1 + d) * un + p * normal(d);
  Fn(1 + dim) = (U(1 + dim) + p) * un;
}

void
computeRiemannFlux(const mfem::Vector & U_L,
                   const mfem::Vector & U_R,
                   const mfem::Vector & normal,
                   int dim,
                   mfem::real_t gamma,
                   RiemannFluxType flux_type,
                   mfem::Vector & Fstar)
{
  const int ncomp = dim + 2;
  Fstar.SetSize(ncomp);

  mfem::Vector F_L(ncomp), F_R(ncomp);
  computeNormalEulerFlux(U_L, normal, dim, gamma, F_L);
  computeNormalEulerFlux(U_R, normal, dim, gamma, F_R);

  const mfem::real_t rho_L = std::max(U_L(0), RHO_FLOOR);
  const mfem::real_t rho_R = std::max(U_R(0), RHO_FLOOR);
  const mfem::real_t p_L = computePressure(U_L, dim, gamma);
  const mfem::real_t p_R = computePressure(U_R, dim, gamma);
  const mfem::real_t c_L = std::sqrt(gamma * p_L / rho_L);
  const mfem::real_t c_R = std::sqrt(gamma * p_R / rho_R);

  mfem::real_t un_L = 0.0, un_R = 0.0;
  for (const auto d : make_range(dim))
  {
    un_L += (U_L(1 + d) / rho_L) * normal(d);
    un_R += (U_R(1 + d) / rho_R) * normal(d);
  }

  if (flux_type == RiemannFluxType::RUSANOV)
  {
    const mfem::real_t smax = std::max(std::abs(un_L) + c_L, std::abs(un_R) + c_R);
    for (const auto c : make_range(ncomp))
      Fstar(c) = 0.5 * (F_L(c) + F_R(c)) - 0.5 * smax * (U_R(c) - U_L(c));
    return;
  }

  // Roe-averaged quantities (shared by HLLC wave speeds and Roe solver)
  const mfem::real_t sL_sqrt = std::sqrt(rho_L);
  const mfem::real_t sR_sqrt = std::sqrt(rho_R);
  const mfem::real_t inv_sum = 1.0 / (sL_sqrt + sR_sqrt);

  mfem::real_t u_roe[3] = {0.0, 0.0, 0.0};
  mfem::real_t u_roe_sq = 0.0;
  mfem::real_t un_roe = 0.0;
  for (const auto d : make_range(dim))
  {
    u_roe[d] = (sL_sqrt * (U_L(1 + d) / rho_L) + sR_sqrt * (U_R(1 + d) / rho_R)) * inv_sum;
    u_roe_sq += u_roe[d] * u_roe[d];
    un_roe += u_roe[d] * normal(d);
  }
  const mfem::real_t H_L = (U_L(1 + dim) + p_L) / rho_L;
  const mfem::real_t H_R = (U_R(1 + dim) + p_R) / rho_R;
  const mfem::real_t H_roe = (sL_sqrt * H_L + sR_sqrt * H_R) * inv_sum;
  const mfem::real_t c_roe =
      std::sqrt(std::max((gamma - 1.0) * (H_roe - 0.5 * u_roe_sq), P_FLOOR));

  if (flux_type == RiemannFluxType::HLLC)
  {
    const mfem::real_t S_L = std::min(un_L - c_L, un_roe - c_roe);
    const mfem::real_t S_R = std::max(un_R + c_R, un_roe + c_roe);

    if (S_L >= 0.0)
    {
      Fstar = F_L;
      return;
    }
    if (S_R <= 0.0)
    {
      Fstar = F_R;
      return;
    }

    const mfem::real_t denom = rho_L * (S_L - un_L) - rho_R * (S_R - un_R);
    const mfem::real_t S_star =
        (p_R - p_L + rho_L * un_L * (S_L - un_L) - rho_R * un_R * (S_R - un_R)) /
        (std::abs(denom) > 1e-14 ? denom : 1e-14);

    auto eval_star = [&](const mfem::Vector & U_k,
                         const mfem::Vector & F_k,
                         mfem::real_t rho_k,
                         mfem::real_t un_k,
                         mfem::real_t p_k,
                         mfem::real_t S_k)
    {
      const mfem::real_t fac = rho_k * (S_k - un_k) / (S_k - S_star);
      mfem::Vector U_star(ncomp);
      U_star(0) = fac;
      for (const auto d : make_range(dim))
        U_star(1 + d) = fac * (U_k(1 + d) / rho_k + (S_star - un_k) * normal(d));
      U_star(1 + dim) =
          fac * (U_k(1 + dim) / rho_k +
                 (S_star - un_k) * (S_star + p_k / (rho_k * (S_k - un_k))));
      for (const auto c : make_range(ncomp))
        Fstar(c) = F_k(c) + S_k * (U_star(c) - U_k(c));
    };

    if (S_star >= 0.0)
      eval_star(U_L, F_L, rho_L, un_L, p_L, S_L);
    else
      eval_star(U_R, F_R, rho_R, un_R, p_R, S_R);
    return;
  }

  // Roe solver with Harten entropy fix
  const mfem::real_t drho = rho_R - rho_L;
  const mfem::real_t dp = p_R - p_L;
  const mfem::real_t dun = un_R - un_L;
  const mfem::real_t eps_ent = 0.1 * c_roe;

  auto entropy_fix = [&](mfem::real_t lam) -> mfem::real_t
  {
    const mfem::real_t al = std::abs(lam);
    return (al < eps_ent) ? 0.5 * (al * al / eps_ent + eps_ent) : al;
  };

  const mfem::real_t lam1 = entropy_fix(un_roe - c_roe);
  const mfem::real_t lam2 = entropy_fix(un_roe);
  const mfem::real_t lam3 = entropy_fix(un_roe + c_roe);

  const mfem::real_t rho_roe = sL_sqrt * sR_sqrt;
  const mfem::real_t inv_2c2 = 0.5 / (c_roe * c_roe);
  const mfem::real_t alpha1 = (dp - rho_roe * c_roe * dun) * inv_2c2;
  const mfem::real_t alpha3 = (dp + rho_roe * c_roe * dun) * inv_2c2;
  const mfem::real_t alpha2 = drho - dp / (c_roe * c_roe);

  mfem::real_t du_t[3] = {0.0, 0.0, 0.0};
  mfem::real_t u_dot_dut = 0.0;
  for (const auto d : make_range(dim))
  {
    du_t[d] = (U_R(1 + d) / rho_R - U_L(1 + d) / rho_L) - dun * normal(d);
    u_dot_dut += u_roe[d] * du_t[d];
  }

  mfem::Vector diss(ncomp);
  diss(0) = lam1 * alpha1 + lam2 * alpha2 + lam3 * alpha3;
  for (const auto d : make_range(dim))
    diss(1 + d) = lam1 * alpha1 * (u_roe[d] - c_roe * normal(d)) +
                  lam2 * (alpha2 * u_roe[d] + rho_roe * du_t[d]) +
                  lam3 * alpha3 * (u_roe[d] + c_roe * normal(d));
  diss(1 + dim) = lam1 * alpha1 * (H_roe - c_roe * un_roe) +
                  lam2 * (0.5 * alpha2 * u_roe_sq + rho_roe * u_dot_dut) +
                  lam3 * alpha3 * (H_roe + c_roe * un_roe);

  for (const auto c : make_range(ncomp))
    Fstar(c) = 0.5 * (F_L(c) + F_R(c)) - 0.5 * diss(c);
}

void
computeViscousFlux(const mfem::Vector & U,
                   const mfem::DenseMatrix & gradU,
                   int dim,
                   mfem::real_t gamma,
                   mfem::real_t R,
                   mfem::real_t mu,
                   mfem::real_t k,
                   mfem::DenseMatrix & Fv)
{
  const int ncomp = dim + 2;
  Fv.SetSize(ncomp, dim);
  Fv = 0.0;

  const mfem::real_t rho = std::max(U(0), RHO_FLOOR);
  const mfem::real_t inv_rho = 1.0 / rho;
  const mfem::real_t cv = R / (gamma - 1.0);

  mfem::real_t u[3] = {0.0, 0.0, 0.0};
  mfem::real_t u2 = 0.0;
  for (const auto i : make_range(dim))
  {
    u[i] = U(1 + i) * inv_rho;
    u2 += u[i] * u[i];
  }

  // grad(u_i)_d = (grad(rho u_i)_d - u_i * grad(rho)_d) / rho
  mfem::real_t gradu[3][3] = {{0.0}};
  mfem::real_t div_u = 0.0;
  for (const auto i : make_range(dim))
  {
    for (const auto d : make_range(dim))
      gradu[i][d] = (gradU(1 + i, d) - u[i] * gradU(0, d)) * inv_rho;
    div_u += gradu[i][i];
  }

  // e_int = (rhoE / rho) - 0.5 |u|^2, T = e_int / cv
  // grad(T)_d = (1 / (rho * cv)) * [ grad(rhoE)_d - (rhoE/rho)*grad(rho)_d - rho * u \cdot grad(u)_d ]
  const mfem::real_t E_tot = U(1 + dim) * inv_rho;
  mfem::real_t gradT[3] = {0.0, 0.0, 0.0};
  for (const auto d : make_range(dim))
  {
    mfem::real_t u_dot_gradu = 0.0;
    for (const auto i : make_range(dim))
      u_dot_gradu += u[i] * gradu[i][d];
    gradT[d] = (gradU(1 + dim, d) - E_tot * gradU(0, d) - rho * u_dot_gradu) / (rho * cv);
  }

  // Viscous stress tensor tau_{i,d} = mu * (gradu[i][d] + gradu[d][i] - (2/3) div_u delta_{id})
  for (const auto d : make_range(dim))
  {
    mfem::real_t tau_dot_u = 0.0;
    for (const auto i : make_range(dim))
    {
      const mfem::real_t tau_id =
          mu * (gradu[i][d] + gradu[d][i] - (i == d ? (2.0 / 3.0) * div_u : 0.0));
      Fv(1 + i, d) = tau_id;
      tau_dot_u += tau_id * u[i];
    }
    Fv(1 + dim, d) = tau_dot_u + k * gradT[d];
  }
}

void
computeBoundaryGhostState(const mfem::Vector & U_L,
                          const mfem::Vector & normal,
                          int dim,
                          mfem::real_t gamma,
                          mfem::real_t R,
                          BoundaryType bc_type,
                          const mfem::Vector & U_inf,
                          mfem::real_t p_out,
                          mfem::real_t T_wall,
                          mfem::Vector & U_R)
{
  const int ncomp = dim + 2;
  U_R.SetSize(ncomp);

  const mfem::real_t rho_L = std::max(U_L(0), RHO_FLOOR);
  const mfem::real_t p_L = computePressure(U_L, dim, gamma);

  switch (bc_type)
  {
    case BoundaryType::SUPERSONIC_INLET:
      U_R = U_inf;
      break;

    case BoundaryType::SUPERSONIC_OUTLET:
      U_R = U_L;
      break;

    case BoundaryType::SUBSONIC_INLET:
    {
      // Prescribe density and velocity from U_inf, extrapolate pressure from interior
      const mfem::real_t rho_in = std::max(U_inf(0), RHO_FLOOR);
      U_R(0) = rho_in;
      mfem::real_t ke = 0.0;
      for (const auto d : make_range(dim))
      {
        U_R(1 + d) = U_inf(1 + d);
        ke += U_R(1 + d) * U_R(1 + d);
      }
      ke *= 0.5 / rho_in;
      U_R(1 + dim) = p_L / (gamma - 1.0) + ke;
      break;
    }

    case BoundaryType::SUBSONIC_OUTLET:
    {
      // Extrapolate density and velocity from interior, prescribe back pressure p_out
      U_R(0) = rho_L;
      mfem::real_t ke = 0.0;
      for (const auto d : make_range(dim))
      {
        U_R(1 + d) = U_L(1 + d);
        ke += U_R(1 + d) * U_R(1 + d);
      }
      ke *= 0.5 / rho_L;
      U_R(1 + dim) = std::max(p_out, P_FLOOR) / (gamma - 1.0) + ke;
      break;
    }

    case BoundaryType::SLIP_WALL:
    {
      // Reflect normal momentum: u_R = u_L - 2 (u_L . n) n
      mfem::real_t rhou_n = 0.0;
      for (const auto d : make_range(dim))
        rhou_n += U_L(1 + d) * normal(d);
      U_R(0) = rho_L;
      for (const auto d : make_range(dim))
        U_R(1 + d) = U_L(1 + d) - 2.0 * rhou_n * normal(d);
      U_R(1 + dim) = U_L(1 + dim);
      break;
    }

    case BoundaryType::NOSLIP_ADIABATIC_WALL:
    {
      U_R(0) = rho_L;
      for (const auto d : make_range(dim))
        U_R(1 + d) = -U_L(1 + d);
      U_R(1 + dim) = U_L(1 + dim);
      break;
    }

    case BoundaryType::NOSLIP_ISOTHERMAL_WALL:
    {
      const mfem::real_t T_L = p_L / (rho_L * R);
      const mfem::real_t T_R = std::max(2.0 * T_wall - T_L, 1e-6);
      const mfem::real_t rho_R = p_L / (R * T_R);
      U_R(0) = rho_R;
      mfem::real_t ke = 0.0;
      for (const auto d : make_range(dim))
      {
        const mfem::real_t u_d = -U_L(1 + d) / rho_L;
        U_R(1 + d) = rho_R * u_d;
        ke += 0.5 * rho_R * u_d * u_d;
      }
      U_R(1 + dim) = p_L / (gamma - 1.0) + ke;
      break;
    }
  }
}

} // namespace Moose::MFEM::CNS

#endif
