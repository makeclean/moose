//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "INSCoupledIntegrators.h"
#include "MooseError.h"
#include "libmesh/int_range.h"
#include <cmath>

using libMesh::make_range;

namespace Moose::MFEM
{

namespace
{
/// Evaluate vector basis values (nd_tot x sdim) for either scalar-FE-repeated (H1/L2) or
/// vector-valued (RT/ND) FiniteElements.
void
evalVectorShape(const mfem::FiniteElement & el,
                mfem::ElementTransformation & Tr,
                const mfem::IntegrationPoint & ip,
                mfem::DenseMatrix & vshape)
{
  const int sdim = Tr.GetSpaceDim();
  if (el.GetRangeType() == mfem::FiniteElement::VECTOR)
  {
    vshape.SetSize(el.GetDof(), sdim);
    el.CalcPhysVShape(Tr, vshape);
  }
  else
  {
    const int nd = el.GetDof();
    mfem::Vector shape(nd);
    el.CalcShape(ip, shape);
    vshape.SetSize(nd * sdim, sdim);
    vshape = 0.0;
    for (const auto c : make_range(sdim))
      for (const auto i : make_range(nd))
        vshape(c * nd + i, c) = shape(i);
  }
}

/// Evaluate directional derivative (n \cdot \nabla) v_i (nd_tot x sdim) on an element.
/// Uses exact CalcPhysDShape for scalar-repeated spaces and finite-difference along n on reference
/// element for Piola-mapped RT spaces.
void
evalNormalGradVShape(const mfem::FiniteElement & el,
                     mfem::ElementTransformation & Tr,
                     const mfem::IntegrationPoint & ip,
                     const mfem::Vector & normal,
                     mfem::DenseMatrix & dn_vshape)
{
  const int sdim = Tr.GetSpaceDim();
  if (el.GetRangeType() == mfem::FiniteElement::SCALAR)
  {
    const int nd = el.GetDof();
    mfem::DenseMatrix dshape(nd, sdim);
    el.CalcPhysDShape(Tr, dshape);
    dn_vshape.SetSize(nd * sdim, sdim);
    dn_vshape = 0.0;
    for (const auto i : make_range(nd))
    {
      mfem::real_t dn_phi = 0.0;
      for (const auto d : make_range(sdim))
        dn_phi += dshape(i, d) * normal(d);
      for (const auto c : make_range(sdim))
        dn_vshape(c * nd + i, c) = dn_phi;
    }
  }
  else
  {
    // For Piola-mapped vector elements (RT), compute directional derivative via centered step
    // in reference coordinates: d(v)/dn = (v(x + eps n) - v(x - eps n)) / (2 eps)
    const int nd = el.GetDof();
    dn_vshape.SetSize(nd, sdim);
    const mfem::DenseMatrix & Jinv = Tr.InverseJacobian();
    mfem::Vector n_ref(sdim);
    Jinv.Mult(normal, n_ref);

    const mfem::real_t eps = 1e-6;
    mfem::IntegrationPoint ip_p = ip, ip_m = ip;
    ip_p.x += eps * n_ref(0);
    ip_m.x -= eps * n_ref(0);
    if (sdim > 1)
    {
      ip_p.y += eps * n_ref(1);
      ip_m.y -= eps * n_ref(1);
    }
    if (sdim > 2)
    {
      ip_p.z += eps * n_ref(2);
      ip_m.z -= eps * n_ref(2);
    }

    mfem::DenseMatrix vp(nd, sdim), vm(nd, sdim);
    Tr.SetIntPoint(&ip_p);
    el.CalcPhysVShape(Tr, vp);
    Tr.SetIntPoint(&ip_m);
    el.CalcPhysVShape(Tr, vm);
    Tr.SetIntPoint(&ip);

    for (const auto i : make_range(nd))
      for (const auto c : make_range(sdim))
        dn_vshape(i, c) = (vp(i, c) - vm(i, c)) / (2.0 * eps);
  }
}
} // namespace

void
INSHDivViscousDGIntegrator::AssembleFaceMatrix(const mfem::FiniteElement & el1,
                                               const mfem::FiniteElement & el2,
                                               mfem::FaceElementTransformations & Trans,
                                               mfem::DenseMatrix & elmat)
{
  const int sdim = Trans.GetSpaceDim();
  const int nd1 =
      (el1.GetRangeType() == mfem::FiniteElement::VECTOR) ? el1.GetDof() : el1.GetDof() * sdim;
  const bool is_bdr = (Trans.Elem2No < 0);
  const int nd2 =
      is_bdr ? 0
             : ((el2.GetRangeType() == mfem::FiniteElement::VECTOR) ? el2.GetDof()
                                                                    : el2.GetDof() * sdim);

  elmat.SetSize(nd1 + nd2, nd1 + nd2);
  elmat = 0.0;

  const int order =
      2 * std::max(el1.GetOrder(), is_bdr ? el1.GetOrder() : el2.GetOrder()) + 2;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(Trans.GetGeometryType(), order);

  mfem::Vector normal(sdim);
  mfem::DenseMatrix vshape1, vshape2, dn1, dn2;

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Trans.SetAllIntPoints(&ip);

    mfem::CalcOrtho(Trans.Jacobian(), normal);
    const mfem::real_t face_w = normal.Norml2();
    normal /= face_w;

    const mfem::real_t w = ip.weight * face_w;
    const mfem::real_t h_f = std::pow(std::max(face_w, 1e-30), 1.0 / std::max(sdim - 1, 1));
    const mfem::real_t mu1 = _mu.Eval(*Trans.Elem1, Trans.GetElement1IntPoint());
    const mfem::real_t mu =
        is_bdr ? mu1 : 0.5 * (mu1 + _mu.Eval(*Trans.Elem2, Trans.GetElement2IntPoint()));
    const mfem::real_t pen = _sigma * mu / h_f;
    const mfem::real_t avg_w = is_bdr ? 1.0 : 0.5;

    evalVectorShape(el1, *Trans.Elem1, Trans.GetElement1IntPoint(), vshape1);
    evalNormalGradVShape(el1, *Trans.Elem1, Trans.GetElement1IntPoint(), normal, dn1);

    // (1, 1) block
    for (const auto i : make_range(nd1))
      for (const auto j : make_range(nd1))
      {
        mfem::real_t val = 0.0;
        for (const auto c : make_range(sdim))
          val += -avg_w * mu * (dn1(j, c) * vshape1(i, c) + dn1(i, c) * vshape1(j, c)) +
                 pen * vshape1(i, c) * vshape1(j, c);
        elmat(i, j) += w * val;
      }

    if (!is_bdr)
    {
      evalVectorShape(el2, *Trans.Elem2, Trans.GetElement2IntPoint(), vshape2);
      evalNormalGradVShape(el2, *Trans.Elem2, Trans.GetElement2IntPoint(), normal, dn2);

      // (1, 2) and (2, 1) blocks
      for (const auto i : make_range(nd1))
        for (const auto j : make_range(nd2))
        {
          mfem::real_t v12 = 0.0, v21 = 0.0;
          for (const auto c : make_range(sdim))
          {
            v12 += -avg_w * mu * (dn2(j, c) * vshape1(i, c) - dn1(i, c) * vshape2(j, c)) -
                   pen * vshape1(i, c) * vshape2(j, c);
            v21 += -avg_w * mu * (-dn1(i, c) * vshape2(j, c) + dn2(j, c) * vshape1(i, c)) -
                   pen * vshape2(j, c) * vshape1(i, c);
          }
          elmat(i, nd1 + j) += w * v12;
          elmat(nd1 + j, i) += w * v21;
        }

      // (2, 2) block
      for (const auto i : make_range(nd2))
        for (const auto j : make_range(nd2))
        {
          mfem::real_t val = 0.0;
          for (const auto c : make_range(sdim))
            val += avg_w * mu * (dn2(j, c) * vshape2(i, c) + dn2(i, c) * vshape2(j, c)) +
                   pen * vshape2(i, c) * vshape2(j, c);
          elmat(nd1 + i, nd1 + j) += w * val;
        }
    }
  }
}

void
INSHDivNitscheLFIntegrator::AssembleRHSElementVect(const mfem::FiniteElement & /*el*/,
                                                   mfem::ElementTransformation & /*Tr*/,
                                                   mfem::Vector & /*elvect*/)
{
  mooseError("INSHDivNitscheLFIntegrator must be used as a boundary face integrator.");
}

void
INSHDivNitscheLFIntegrator::AssembleRHSElementVect(const mfem::FiniteElement & el,
                                                   mfem::FaceElementTransformations & Tr,
                                                   mfem::Vector & elvect)
{
  const int sdim = Tr.GetSpaceDim();
  const int nd =
      (el.GetRangeType() == mfem::FiniteElement::VECTOR) ? el.GetDof() : el.GetDof() * sdim;
  elvect.SetSize(nd);
  elvect = 0.0;

  const int order = 2 * el.GetOrder() + 2;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(Tr.GetGeometryType(), order);

  mfem::Vector normal(sdim), u_d(sdim);
  mfem::DenseMatrix vshape, dn;

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetAllIntPoints(&ip);

    mfem::CalcOrtho(Tr.Jacobian(), normal);
    const mfem::real_t face_w = normal.Norml2();
    normal /= face_w;

    const mfem::real_t w = ip.weight * face_w;
    const mfem::real_t h_f = std::pow(std::max(face_w, 1e-30), 1.0 / std::max(sdim - 1, 1));
    const mfem::real_t mu = _mu.Eval(*Tr.Elem1, Tr.GetElement1IntPoint());
    const mfem::real_t pen = _sigma * mu / h_f;

    _u_bc.Eval(u_d, Tr, ip);
    evalVectorShape(el, *Tr.Elem1, Tr.GetElement1IntPoint(), vshape);
    evalNormalGradVShape(el, *Tr.Elem1, Tr.GetElement1IntPoint(), normal, dn);

    for (const auto i : make_range(nd))
    {
      mfem::real_t val = 0.0;
      for (const auto c : make_range(sdim))
        val += (-mu * dn(i, c) + pen * vshape(i, c)) * u_d(c);
      elvect(i) += w * val;
    }
  }
}

void
INSEnergyAdvectionIntegrator::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement *> & el,
    mfem::ElementTransformation & Tr,
    const mfem::Array<const mfem::Vector *> & elfun,
    const mfem::Array<mfem::Vector *> & elvect)
{
  const auto & el_u = *el[_u_block];
  const auto & el_T = *el[_T_block];
  const int nd_T = el_T.GetDof();
  const int sdim = Tr.GetSpaceDim();

  for (const auto b : make_range(elvect.Size()))
    if (elvect[b])
    {
      elvect[b]->SetSize(elfun[b]->Size());
      (*elvect[b]) = 0.0;
    }

  const int order = 2 * std::max(el_u.GetOrder(), el_T.GetOrder()) + Tr.OrderGrad(&el_T) + 1;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el_T.GetGeomType(), order);

  mfem::DenseMatrix vshape_u, dshape_T(nd_T, sdim);
  mfem::Vector shape_T(nd_T), u(sdim), grad_T(sdim);

  const auto & u_vec = *elfun[_u_block];
  const auto & T_vec = *elfun[_T_block];
  auto & res_T = *elvect[_T_block];

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    evalVectorShape(el_u, Tr, ip, vshape_u);
    el_T.CalcShape(ip, shape_T);
    el_T.CalcPhysDShape(Tr, dshape_T);

    const mfem::real_t w = ip.weight * Tr.Weight() * _rho.Eval(Tr, ip) * _cp.Eval(Tr, ip);

    u = 0.0;
    for (const auto j : make_range(vshape_u.Height()))
      for (const auto c : make_range(sdim))
        u(c) += u_vec(j) * vshape_u(j, c);

    grad_T = 0.0;
    for (const auto j : make_range(nd_T))
      for (const auto d : make_range(sdim))
        grad_T(d) += T_vec(j) * dshape_T(j, d);

    mfem::real_t u_dot_gradT = 0.0;
    for (const auto d : make_range(sdim))
      u_dot_gradT += u(d) * grad_T(d);

    for (const auto i : make_range(nd_T))
      res_T(i) += w * u_dot_gradT * shape_T(i);
  }
}

void
INSEnergyAdvectionIntegrator::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement *> & el,
    mfem::ElementTransformation & Tr,
    const mfem::Array<const mfem::Vector *> & elfun,
    const mfem::Array2D<mfem::DenseMatrix *> & elmats)
{
  const auto & el_u = *el[_u_block];
  const auto & el_T = *el[_T_block];
  const int nd_T = el_T.GetDof();
  const int sdim = Tr.GetSpaceDim();

  for (const auto r : make_range(elmats.NumRows()))
    for (const auto c : make_range(elmats.NumCols()))
      if (elmats(r, c))
      {
        elmats(r, c)->SetSize(elfun[r]->Size(), elfun[c]->Size());
        (*elmats(r, c)) = 0.0;
      }

  const int order = 2 * std::max(el_u.GetOrder(), el_T.GetOrder()) + Tr.OrderGrad(&el_T) + 1;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el_T.GetGeomType(), order);

  mfem::DenseMatrix vshape_u, dshape_T(nd_T, sdim);
  mfem::Vector shape_T(nd_T), u(sdim), grad_T(sdim);

  const auto & u_vec = *elfun[_u_block];
  const auto & T_vec = *elfun[_T_block];
  auto & J_TT = *elmats(_T_block, _T_block);
  auto & J_Tu = *elmats(_T_block, _u_block);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    evalVectorShape(el_u, Tr, ip, vshape_u);
    el_T.CalcShape(ip, shape_T);
    el_T.CalcPhysDShape(Tr, dshape_T);

    const mfem::real_t w = ip.weight * Tr.Weight() * _rho.Eval(Tr, ip) * _cp.Eval(Tr, ip);
    const int nd_u_tot = vshape_u.Height();

    u = 0.0;
    for (const auto j : make_range(nd_u_tot))
      for (const auto c : make_range(sdim))
        u(c) += u_vec(j) * vshape_u(j, c);

    grad_T = 0.0;
    for (const auto j : make_range(nd_T))
      for (const auto d : make_range(sdim))
        grad_T(d) += T_vec(j) * dshape_T(j, d);

    for (const auto i : make_range(nd_T))
    {
      const mfem::real_t w_phi_i = w * shape_T(i);
      for (const auto j : make_range(nd_T))
      {
        mfem::real_t u_dot_dphi_j = 0.0;
        for (const auto d : make_range(sdim))
          u_dot_dphi_j += u(d) * dshape_T(j, d);
        J_TT(i, j) += w_phi_i * u_dot_dphi_j;
      }

      for (const auto j : make_range(nd_u_tot))
      {
        mfem::real_t du_dot_gradT = 0.0;
        for (const auto c : make_range(sdim))
          du_dot_gradT += vshape_u(j, c) * grad_T(c);
        J_Tu(i, j) += w_phi_i * du_dot_gradT;
      }
    }
  }
}

void
INSBoussinesqIntegrator::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement *> & el,
    mfem::ElementTransformation & Tr,
    const mfem::Array<const mfem::Vector *> & elfun,
    const mfem::Array<mfem::Vector *> & elvect)
{
  const auto & el_u = *el[_u_block];
  const auto & el_T = *el[_T_block];
  const int nd_T = el_T.GetDof();
  const int sdim = Tr.GetSpaceDim();

  for (const auto b : make_range(elvect.Size()))
    if (elvect[b])
    {
      elvect[b]->SetSize(elfun[b]->Size());
      (*elvect[b]) = 0.0;
    }

  const int order = el_u.GetOrder() + el_T.GetOrder() + 2;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el_u.GetGeomType(), order);

  mfem::DenseMatrix vshape_u;
  mfem::Vector shape_T(nd_T), g(sdim);

  const auto & T_vec = *elfun[_T_block];
  auto & res_u = *elvect[_u_block];

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    evalVectorShape(el_u, Tr, ip, vshape_u);
    el_T.CalcShape(ip, shape_T);

    const mfem::real_t T_val = shape_T * T_vec;
    const mfem::real_t coeff = ip.weight * Tr.Weight() * _rho0.Eval(Tr, ip) * _alpha.Eval(Tr, ip) *
                               (T_val - _T_ref.Eval(Tr, ip));
    _gravity.Eval(g, Tr, ip);

    for (const auto i : make_range(vshape_u.Height()))
    {
      mfem::real_t g_dot_v = 0.0;
      for (const auto c : make_range(sdim))
        g_dot_v += g(c) * vshape_u(i, c);
      res_u(i) += coeff * g_dot_v;
    }
  }
}

void
INSBoussinesqIntegrator::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement *> & el,
    mfem::ElementTransformation & Tr,
    const mfem::Array<const mfem::Vector *> & elfun,
    const mfem::Array2D<mfem::DenseMatrix *> & elmats)
{
  const auto & el_u = *el[_u_block];
  const auto & el_T = *el[_T_block];
  const int nd_T = el_T.GetDof();
  const int sdim = Tr.GetSpaceDim();

  for (const auto r : make_range(elmats.NumRows()))
    for (const auto c : make_range(elmats.NumCols()))
      if (elmats(r, c))
      {
        elmats(r, c)->SetSize(elfun[r]->Size(), elfun[c]->Size());
        (*elmats(r, c)) = 0.0;
      }

  const int order = el_u.GetOrder() + el_T.GetOrder() + 2;
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el_u.GetGeomType(), order);

  mfem::DenseMatrix vshape_u;
  mfem::Vector shape_T(nd_T), g(sdim);
  auto & J_uT = *elmats(_u_block, _T_block);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    evalVectorShape(el_u, Tr, ip, vshape_u);
    el_T.CalcShape(ip, shape_T);

    const mfem::real_t coeff = ip.weight * Tr.Weight() * _rho0.Eval(Tr, ip) * _alpha.Eval(Tr, ip);
    _gravity.Eval(g, Tr, ip);

    for (const auto i : make_range(vshape_u.Height()))
    {
      mfem::real_t g_dot_v = 0.0;
      for (const auto c : make_range(sdim))
        g_dot_v += g(c) * vshape_u(i, c);
      for (const auto j : make_range(nd_T))
        J_uT(i, j) += coeff * g_dot_v * shape_T(j);
    }
  }
}

} // namespace Moose::MFEM

#endif
