//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "CNSIntegrators.h"
#include "libmesh/int_range.h"
#include <algorithm>
#include <cmath>

using libMesh::make_range;

namespace Moose::MFEM::CNS
{

namespace
{
/// Evaluate state U (size ncomp) at a quadrature point from by-nodes element DoFs.
void
evalState(const mfem::Vector & elfun,
          int offset,
          int nd,
          int ncomp,
          const mfem::Vector & shape,
          mfem::Vector & U)
{
  U.SetSize(ncomp);
  U = 0.0;
  for (const auto c : make_range(ncomp))
    for (const auto j : make_range(nd))
      U(c) += elfun(offset + c * nd + j) * shape(j);
}

/// Evaluate state U and its physical gradient gradU (ncomp x sdim) at a quadrature point.
void
evalStateAndGrad(const mfem::Vector & elfun,
                 int offset,
                 int nd,
                 int ncomp,
                 int sdim,
                 const mfem::Vector & shape,
                 const mfem::DenseMatrix & dshape,
                 mfem::Vector & U,
                 mfem::DenseMatrix & gradU)
{
  U.SetSize(ncomp);
  gradU.SetSize(ncomp, sdim);
  U = 0.0;
  gradU = 0.0;
  for (const auto c : make_range(ncomp))
    for (const auto j : make_range(nd))
    {
      const mfem::real_t val = elfun(offset + c * nd + j);
      U(c) += val * shape(j);
      for (const auto d : make_range(sdim))
        gradU(c, d) += val * dshape(j, d);
    }
}

/// Compute local (ncomp x ncomp) flux Jacobians dF*/dU_L and dF*/dU_R via centered differences
/// on the local Riemann flux function (exact to ~1e-10 for Rusanov, HLLC, and Roe).
void
computeRiemannFluxJacobians(const mfem::Vector & U_L,
                            const mfem::Vector & U_R,
                            const mfem::Vector & normal,
                            int dim,
                            mfem::real_t gamma,
                            RiemannFluxType flux_type,
                            mfem::DenseMatrix & dF_dUL,
                            mfem::DenseMatrix & dF_dUR)
{
  const int ncomp = dim + 2;
  dF_dUL.SetSize(ncomp, ncomp);
  dF_dUR.SetSize(ncomp, ncomp);

  mfem::Vector U_pert(ncomp), F_p(ncomp), F_m(ncomp);

  for (const auto k : make_range(ncomp))
  {
    const mfem::real_t epsL = 1e-7 * std::max<mfem::real_t>(1.0, std::abs(U_L(k)));
    U_pert = U_L;
    U_pert(k) = U_L(k) + epsL;
    computeRiemannFlux(U_pert, U_R, normal, dim, gamma, flux_type, F_p);
    U_pert(k) = U_L(k) - epsL;
    computeRiemannFlux(U_pert, U_R, normal, dim, gamma, flux_type, F_m);
    for (const auto c : make_range(ncomp))
      dF_dUL(c, k) = (F_p(c) - F_m(c)) / (2.0 * epsL);

    const mfem::real_t epsR = 1e-7 * std::max<mfem::real_t>(1.0, std::abs(U_R(k)));
    U_pert = U_R;
    U_pert(k) = U_R(k) + epsR;
    computeRiemannFlux(U_L, U_pert, normal, dim, gamma, flux_type, F_p);
    U_pert(k) = U_R(k) - epsR;
    computeRiemannFlux(U_L, U_pert, normal, dim, gamma, flux_type, F_m);
    for (const auto c : make_range(ncomp))
      dF_dUR(c, k) = (F_p(c) - F_m(c)) / (2.0 * epsR);
  }
}
} // namespace

// ============================================================================
// CNSEulerVolumeIntegrator
// ============================================================================

void
CNSEulerVolumeIntegrator::AssembleElementVector(const mfem::FiniteElement & el,
                                                mfem::ElementTransformation & Tr,
                                                const mfem::Vector & elfun,
                                                mfem::Vector & elvect)
{
  const int nd = el.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int ncomp = sdim + 2;

  elvect.SetSize(nd * ncomp);
  elvect = 0.0;

  const int order = 2 * el.GetOrder() + Tr.OrderGrad(&el) + 2;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el.GetGeomType(), order);

  mfem::Vector shape(nd), U(ncomp);
  mfem::DenseMatrix dshape(nd, sdim), F(ncomp, sdim);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    el.CalcShape(ip, shape);
    el.CalcPhysDShape(Tr, dshape);

    evalState(elfun, 0, nd, ncomp, shape, U);
    computeEulerFlux(U, sdim, _gamma, F);

    const mfem::real_t w = ip.weight * Tr.Weight();
    for (const auto c : make_range(ncomp))
      for (const auto i : make_range(nd))
      {
        mfem::real_t dot = 0.0;
        for (const auto d : make_range(sdim))
          dot += F(c, d) * dshape(i, d);
        elvect(c * nd + i) -= w * dot;
      }
  }
}

void
CNSEulerVolumeIntegrator::AssembleElementGrad(const mfem::FiniteElement & el,
                                              mfem::ElementTransformation & Tr,
                                              const mfem::Vector & elfun,
                                              mfem::DenseMatrix & elmat)
{
  const int nd = el.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int ncomp = sdim + 2;

  elmat.SetSize(nd * ncomp, nd * ncomp);
  elmat = 0.0;

  const int order = 2 * el.GetOrder() + Tr.OrderGrad(&el) + 2;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el.GetGeomType(), order);

  mfem::Vector shape(nd), U(ncomp);
  mfem::DenseMatrix dshape(nd, sdim), A_d(ncomp, ncomp);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    el.CalcShape(ip, shape);
    el.CalcPhysDShape(Tr, dshape);

    evalState(elfun, 0, nd, ncomp, shape, U);
    const mfem::real_t w = ip.weight * Tr.Weight();

    for (const auto d : make_range(sdim))
    {
      computeEulerFluxJacobian(U, d, sdim, _gamma, A_d);
      for (const auto i : make_range(nd))
      {
        const mfem::real_t w_dphi = -w * dshape(i, d);
        for (const auto j : make_range(nd))
        {
          const mfem::real_t fac = w_dphi * shape(j);
          for (const auto c1 : make_range(ncomp))
            for (const auto c2 : make_range(ncomp))
              elmat(c1 * nd + i, c2 * nd + j) += fac * A_d(c1, c2);
        }
      }
    }
  }
}

// ============================================================================
// CNSEulerFaceFluxIntegrator
// ============================================================================

void
CNSEulerFaceFluxIntegrator::AssembleFaceVector(const mfem::FiniteElement & el1,
                                               const mfem::FiniteElement & el2,
                                               mfem::FaceElementTransformations & Tr,
                                               const mfem::Vector & elfun,
                                               mfem::Vector & elvect)
{
  const int nd1 = el1.GetDof();
  const int nd2 = el2.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int ncomp = sdim + 2;
  const int off2 = nd1 * ncomp;

  elvect.SetSize((nd1 + nd2) * ncomp);
  elvect = 0.0;

  const int order = 2 * std::max(el1.GetOrder(), el2.GetOrder()) + 2;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(Tr.GetGeometryType(), order);

  mfem::Vector shape1(nd1), shape2(nd2), normal(sdim);
  mfem::Vector U_L(ncomp), U_R(ncomp), Fstar(ncomp);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetAllIntPoints(&ip);

    mfem::CalcOrtho(Tr.Jacobian(), normal);
    const mfem::real_t face_w = normal.Norml2();
    normal /= face_w;
    const mfem::real_t w = ip.weight * face_w;

    el1.CalcShape(Tr.GetElement1IntPoint(), shape1);
    el2.CalcShape(Tr.GetElement2IntPoint(), shape2);

    evalState(elfun, 0, nd1, ncomp, shape1, U_L);
    evalState(elfun, off2, nd2, ncomp, shape2, U_R);
    computeRiemannFlux(U_L, U_R, normal, sdim, _gamma, _flux_type, Fstar);

    for (const auto c : make_range(ncomp))
    {
      const mfem::real_t wf = w * Fstar(c);
      for (const auto i : make_range(nd1))
        elvect(c * nd1 + i) += wf * shape1(i);
      for (const auto i : make_range(nd2))
        elvect(off2 + c * nd2 + i) -= wf * shape2(i);
    }
  }
}

void
CNSEulerFaceFluxIntegrator::AssembleFaceGrad(const mfem::FiniteElement & el1,
                                             const mfem::FiniteElement & el2,
                                             mfem::FaceElementTransformations & Tr,
                                             const mfem::Vector & elfun,
                                             mfem::DenseMatrix & elmat)
{
  const int nd1 = el1.GetDof();
  const int nd2 = el2.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int ncomp = sdim + 2;
  const int off2 = nd1 * ncomp;

  elmat.SetSize((nd1 + nd2) * ncomp, (nd1 + nd2) * ncomp);
  elmat = 0.0;

  const int order = 2 * std::max(el1.GetOrder(), el2.GetOrder()) + 2;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(Tr.GetGeometryType(), order);

  mfem::Vector shape1(nd1), shape2(nd2), normal(sdim);
  mfem::Vector U_L(ncomp), U_R(ncomp);
  mfem::DenseMatrix dF_dUL(ncomp, ncomp), dF_dUR(ncomp, ncomp);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetAllIntPoints(&ip);

    mfem::CalcOrtho(Tr.Jacobian(), normal);
    const mfem::real_t face_w = normal.Norml2();
    normal /= face_w;
    const mfem::real_t w = ip.weight * face_w;

    el1.CalcShape(Tr.GetElement1IntPoint(), shape1);
    el2.CalcShape(Tr.GetElement2IntPoint(), shape2);

    evalState(elfun, 0, nd1, ncomp, shape1, U_L);
    evalState(elfun, off2, nd2, ncomp, shape2, U_R);
    computeRiemannFluxJacobians(U_L, U_R, normal, sdim, _gamma, _flux_type, dF_dUL, dF_dUR);

    for (const auto c1 : make_range(ncomp))
      for (const auto c2 : make_range(ncomp))
      {
        const mfem::real_t JL = w * dF_dUL(c1, c2);
        const mfem::real_t JR = w * dF_dUR(c1, c2);

        for (const auto i : make_range(nd1))
        {
          for (const auto j : make_range(nd1))
            elmat(c1 * nd1 + i, c2 * nd1 + j) += JL * shape1(i) * shape1(j);
          for (const auto j : make_range(nd2))
            elmat(c1 * nd1 + i, off2 + c2 * nd2 + j) += JR * shape1(i) * shape2(j);
        }

        for (const auto i : make_range(nd2))
        {
          for (const auto j : make_range(nd1))
            elmat(off2 + c1 * nd2 + i, c2 * nd1 + j) -= JL * shape2(i) * shape1(j);
          for (const auto j : make_range(nd2))
            elmat(off2 + c1 * nd2 + i, off2 + c2 * nd2 + j) -= JR * shape2(i) * shape2(j);
        }
      }
  }
}

// ============================================================================
// CNSViscousVolumeIntegrator
// ============================================================================

void
CNSViscousVolumeIntegrator::AssembleElementVector(const mfem::FiniteElement & el,
                                                  mfem::ElementTransformation & Tr,
                                                  const mfem::Vector & elfun,
                                                  mfem::Vector & elvect)
{
  const int nd = el.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int ncomp = sdim + 2;

  elvect.SetSize(nd * ncomp);
  elvect = 0.0;

  const int order = 2 * el.GetOrder() + Tr.OrderGrad(&el) + 1;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el.GetGeomType(), order);

  mfem::Vector shape(nd), U(ncomp);
  mfem::DenseMatrix dshape(nd, sdim), gradU(ncomp, sdim), Fv(ncomp, sdim);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    el.CalcShape(ip, shape);
    el.CalcPhysDShape(Tr, dshape);

    evalStateAndGrad(elfun, 0, nd, ncomp, sdim, shape, dshape, U, gradU);
    computeViscousFlux(U, gradU, sdim, _gamma, _R, _mu.Eval(Tr, ip), _k.Eval(Tr, ip), Fv);

    const mfem::real_t w = ip.weight * Tr.Weight();
    for (const auto c : make_range(ncomp))
      for (const auto i : make_range(nd))
      {
        mfem::real_t dot = 0.0;
        for (const auto d : make_range(sdim))
          dot += Fv(c, d) * dshape(i, d);
        elvect(c * nd + i) += w * dot;
      }
  }
}

void
CNSViscousVolumeIntegrator::AssembleElementGrad(const mfem::FiniteElement & el,
                                                mfem::ElementTransformation & Tr,
                                                const mfem::Vector & elfun,
                                                mfem::DenseMatrix & elmat)
{
  // Exact element Jacobian via column-wise centered finite difference on the local element residual
  const int n = elfun.Size();
  elmat.SetSize(n, n);
  mfem::Vector u_pert(elfun), rp(n), rm(n);
  for (const auto j : make_range(n))
  {
    const mfem::real_t eps = 1e-7 * std::max<mfem::real_t>(1.0, std::abs(elfun(j)));
    u_pert(j) = elfun(j) + eps;
    AssembleElementVector(el, Tr, u_pert, rp);
    u_pert(j) = elfun(j) - eps;
    AssembleElementVector(el, Tr, u_pert, rm);
    u_pert(j) = elfun(j);
    for (const auto i : make_range(n))
      elmat(i, j) = (rp(i) - rm(i)) / (2.0 * eps);
  }
}

// ============================================================================
// CNSViscousFaceIntegrator
// ============================================================================

void
CNSViscousFaceIntegrator::AssembleFaceVector(const mfem::FiniteElement & el1,
                                             const mfem::FiniteElement & el2,
                                             mfem::FaceElementTransformations & Tr,
                                             const mfem::Vector & elfun,
                                             mfem::Vector & elvect)
{
  const int nd1 = el1.GetDof();
  const int nd2 = el2.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int ncomp = sdim + 2;
  const int off2 = nd1 * ncomp;

  elvect.SetSize((nd1 + nd2) * ncomp);
  elvect = 0.0;

  const int order = 2 * std::max(el1.GetOrder(), el2.GetOrder()) + 2;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(Tr.GetGeometryType(), order);

  mfem::Vector shape1(nd1), shape2(nd2), normal(sdim);
  mfem::DenseMatrix dshape1(nd1, sdim), dshape2(nd2, sdim);
  mfem::Vector U_L(ncomp), U_R(ncomp);
  mfem::DenseMatrix gradU_L(ncomp, sdim), gradU_R(ncomp, sdim), Fv_L(ncomp, sdim),
      Fv_R(ncomp, sdim);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetAllIntPoints(&ip);

    mfem::CalcOrtho(Tr.Jacobian(), normal);
    const mfem::real_t face_w = normal.Norml2();
    normal /= face_w;
    const mfem::real_t w = ip.weight * face_w;
    const mfem::real_t h_f = std::pow(std::max(face_w, 1e-30), 1.0 / std::max(sdim - 1, 1));

    el1.CalcShape(Tr.GetElement1IntPoint(), shape1);
    el2.CalcShape(Tr.GetElement2IntPoint(), shape2);
    el1.CalcPhysDShape(*Tr.Elem1, dshape1);
    el2.CalcPhysDShape(*Tr.Elem2, dshape2);

    evalStateAndGrad(elfun, 0, nd1, ncomp, sdim, shape1, dshape1, U_L, gradU_L);
    evalStateAndGrad(elfun, off2, nd2, ncomp, sdim, shape2, dshape2, U_R, gradU_R);

    const mfem::real_t mu1 = _mu.Eval(*Tr.Elem1, Tr.GetElement1IntPoint());
    const mfem::real_t mu2 = _mu.Eval(*Tr.Elem2, Tr.GetElement2IntPoint());
    const mfem::real_t k1 = _k.Eval(*Tr.Elem1, Tr.GetElement1IntPoint());
    const mfem::real_t k2 = _k.Eval(*Tr.Elem2, Tr.GetElement2IntPoint());

    computeViscousFlux(U_L, gradU_L, sdim, _gamma, _R, mu1, k1, Fv_L);
    computeViscousFlux(U_R, gradU_R, sdim, _gamma, _R, mu2, k2, Fv_R);

    const mfem::real_t pen = _sigma * 0.5 * (mu1 + mu2) / h_f;

    for (const auto c : make_range(ncomp))
    {
      mfem::real_t avg_fvn = 0.0;
      for (const auto d : make_range(sdim))
        avg_fvn += 0.5 * (Fv_L(c, d) + Fv_R(c, d)) * normal(d);

      // Penalty applies to momentum & energy components (mass has zero viscous flux)
      const mfem::real_t jump_u = (c > 0) ? (U_L(c) - U_R(c)) : 0.0;
      const mfem::real_t flux_c = -avg_fvn + pen * jump_u;

      for (const auto i : make_range(nd1))
        elvect(c * nd1 + i) += w * flux_c * shape1(i);
      for (const auto i : make_range(nd2))
        elvect(off2 + c * nd2 + i) -= w * flux_c * shape2(i);
    }
  }
}

void
CNSViscousFaceIntegrator::AssembleFaceGrad(const mfem::FiniteElement & el1,
                                           const mfem::FiniteElement & el2,
                                           mfem::FaceElementTransformations & Tr,
                                           const mfem::Vector & elfun,
                                           mfem::DenseMatrix & elmat)
{
  const int n = elfun.Size();
  elmat.SetSize(n, n);
  mfem::Vector u_pert(elfun), rp(n), rm(n);
  for (const auto j : make_range(n))
  {
    const mfem::real_t eps = 1e-7 * std::max<mfem::real_t>(1.0, std::abs(elfun(j)));
    u_pert(j) = elfun(j) + eps;
    AssembleFaceVector(el1, el2, Tr, u_pert, rp);
    u_pert(j) = elfun(j) - eps;
    AssembleFaceVector(el1, el2, Tr, u_pert, rm);
    u_pert(j) = elfun(j);
    for (const auto i : make_range(n))
      elmat(i, j) = (rp(i) - rm(i)) / (2.0 * eps);
  }
}

// ============================================================================
// CNSShockCapturingIntegrator
// ============================================================================

mfem::real_t
CNSShockCapturingIntegrator::computeArtificialViscosity(const mfem::FiniteElement & el,
                                                        mfem::ElementTransformation & Tr,
                                                        const mfem::Vector & elfun) const
{
  const int nd = el.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int p = std::max(el.GetOrder(), 1);

  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el.GetGeomType(), 2 * p + 1);
  mfem::Vector shape(nd), U(sdim + 2);
  mfem::real_t vol = 0.0, rho_mean = 0.0, max_lam = 0.0;

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    el.CalcShape(ip, shape);
    evalState(elfun, 0, nd, sdim + 2, shape, U);

    const mfem::real_t w = ip.weight * Tr.Weight();
    vol += w;
    rho_mean += w * U(0);

    const mfem::real_t rho = std::max(U(0), 1e-12);
    mfem::real_t u2 = 0.0;
    for (const auto d : make_range(sdim))
      u2 += (U(1 + d) / rho) * (U(1 + d) / rho);
    const mfem::real_t lam = std::sqrt(u2) + computeSoundSpeed(U, sdim, _gamma);
    max_lam = std::max(max_lam, lam);
  }

  rho_mean /= std::max(vol, 1e-30);
  mfem::real_t num = 0.0, den = 0.0;
  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    el.CalcShape(ip, shape);
    evalState(elfun, 0, nd, sdim + 2, shape, U);
    const mfem::real_t w = ip.weight * Tr.Weight();
    num += w * (U(0) - rho_mean) * (U(0) - rho_mean);
    den += w * U(0) * U(0);
  }

  // Smooth Persson-Peraire indicator s_e = log10(num / den)
  const mfem::real_t se = std::log10(std::max(num / std::max(den, 1e-30), 1e-30));
  const mfem::real_t s0 = _s0_offset - 4.0 * std::log10(static_cast<mfem::real_t>(p));
  const mfem::real_t h = std::pow(std::max(vol, 1e-30), 1.0 / static_cast<mfem::real_t>(sdim));
  const mfem::real_t eps0 = _eps_scale * (h / static_cast<mfem::real_t>(p)) * max_lam;

  if (se <= s0 - _kappa)
    return 0.0;
  if (se >= s0 + _kappa)
    return eps0;
  return 0.5 * eps0 * (1.0 + std::sin(0.5 * M_PI * (se - s0) / _kappa));
}

void
CNSShockCapturingIntegrator::AssembleElementVector(const mfem::FiniteElement & el,
                                                   mfem::ElementTransformation & Tr,
                                                   const mfem::Vector & elfun,
                                                   mfem::Vector & elvect)
{
  const int nd = el.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int ncomp = sdim + 2;

  elvect.SetSize(nd * ncomp);
  elvect = 0.0;

  const mfem::real_t eps_e = computeArtificialViscosity(el, Tr, elfun);
  if (eps_e <= 0.0)
    return;

  const int order = 2 * el.GetOrder() + Tr.OrderGrad(&el);
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el.GetGeomType(), order);

  mfem::Vector shape(nd), U(ncomp);
  mfem::DenseMatrix dshape(nd, sdim), gradU(ncomp, sdim);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    el.CalcShape(ip, shape);
    el.CalcPhysDShape(Tr, dshape);
    evalStateAndGrad(elfun, 0, nd, ncomp, sdim, shape, dshape, U, gradU);

    const mfem::real_t w = ip.weight * Tr.Weight() * eps_e;
    for (const auto c : make_range(ncomp))
      for (const auto i : make_range(nd))
      {
        mfem::real_t dot = 0.0;
        for (const auto d : make_range(sdim))
          dot += gradU(c, d) * dshape(i, d);
        elvect(c * nd + i) += w * dot;
      }
  }
}

void
CNSShockCapturingIntegrator::AssembleElementGrad(const mfem::FiniteElement & el,
                                                 mfem::ElementTransformation & Tr,
                                                 const mfem::Vector & elfun,
                                                 mfem::DenseMatrix & elmat)
{
  const int n = elfun.Size();
  elmat.SetSize(n, n);
  mfem::Vector u_pert(elfun), rp(n), rm(n);
  for (const auto j : make_range(n))
  {
    const mfem::real_t eps = 1e-7 * std::max<mfem::real_t>(1.0, std::abs(elfun(j)));
    u_pert(j) = elfun(j) + eps;
    AssembleElementVector(el, Tr, u_pert, rp);
    u_pert(j) = elfun(j) - eps;
    AssembleElementVector(el, Tr, u_pert, rm);
    u_pert(j) = elfun(j);
    for (const auto i : make_range(n))
      elmat(i, j) = (rp(i) - rm(i)) / (2.0 * eps);
  }
}

// ============================================================================
// CNSBoundaryFaceIntegrator
// ============================================================================

void
CNSBoundaryFaceIntegrator::AssembleFaceVector(const mfem::FiniteElement & el1,
                                              const mfem::FiniteElement & /*el2*/,
                                              mfem::FaceElementTransformations & Tr,
                                              const mfem::Vector & elfun,
                                              mfem::Vector & elvect)
{
  const int nd1 = el1.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int ncomp = sdim + 2;

  elvect.SetSize(nd1 * ncomp);
  elvect = 0.0;

  const int order = 2 * el1.GetOrder() + 2;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(Tr.GetGeometryType(), order);

  mfem::Vector shape1(nd1), normal(sdim);
  mfem::Vector U_L(ncomp), U_R(ncomp), Fstar(ncomp);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetAllIntPoints(&ip);

    mfem::CalcOrtho(Tr.Jacobian(), normal);
    const mfem::real_t face_w = normal.Norml2();
    normal /= face_w;
    const mfem::real_t w = ip.weight * face_w;

    el1.CalcShape(Tr.GetElement1IntPoint(), shape1);
    evalState(elfun, 0, nd1, ncomp, shape1, U_L);
    computeBoundaryGhostState(U_L, normal, sdim, _gamma, _R, _bc_type, _U_inf, _p_out, _T_wall, U_R);
    computeRiemannFlux(U_L, U_R, normal, sdim, _gamma, _flux_type, Fstar);

    for (const auto c : make_range(ncomp))
    {
      const mfem::real_t wf = w * Fstar(c);
      for (const auto i : make_range(nd1))
        elvect(c * nd1 + i) += wf * shape1(i);
    }
  }
}

void
CNSBoundaryFaceIntegrator::AssembleFaceGrad(const mfem::FiniteElement & el1,
                                            const mfem::FiniteElement & el2,
                                            mfem::FaceElementTransformations & Tr,
                                            const mfem::Vector & elfun,
                                            mfem::DenseMatrix & elmat)
{
  const int n = elfun.Size();
  elmat.SetSize(n, n);
  mfem::Vector u_pert(elfun), rp(n), rm(n);
  for (const auto j : make_range(n))
  {
    const mfem::real_t eps = 1e-7 * std::max<mfem::real_t>(1.0, std::abs(elfun(j)));
    u_pert(j) = elfun(j) + eps;
    AssembleFaceVector(el1, el2, Tr, u_pert, rp);
    u_pert(j) = elfun(j) - eps;
    AssembleFaceVector(el1, el2, Tr, u_pert, rm);
    u_pert(j) = elfun(j);
    for (const auto i : make_range(n))
      elmat(i, j) = (rp(i) - rm(i)) / (2.0 * eps);
  }
}

} // namespace Moose::MFEM::CNS

#endif
