//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "INSEnergyStabilizationIntegrator.h"
#include "INSStabilizationUtils.h"
#include "libmesh/int_range.h"
#include <cmath>

using libMesh::make_range;

namespace Moose::MFEM
{

void
INSEnergyStabilizationIntegrator::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement *> & el,
    mfem::ElementTransformation & Tr,
    const mfem::Array<const mfem::Vector *> & elfun,
    const mfem::Array<mfem::Vector *> & elvect)
{
  const auto & el_u = *el[_u_block];
  const auto & el_T = *el[_T_block];
  const int nd_u = el_u.GetDof();
  const int nd_T = el_T.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int vdim = elfun[_u_block]->Size() / nd_u;

  for (const auto b : make_range(elvect.Size()))
    if (elvect[b])
    {
      elvect[b]->SetSize(elfun[b]->Size());
      (*elvect[b]) = 0.0;
    }

  const mfem::real_t h = computeElementSize(el_T, Tr);
  const int order = 3 * std::max(el_u.GetOrder(), el_T.GetOrder()) + Tr.OrderGrad(&el_T);
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el_T.GetGeomType(), order);

  // FiniteElement::CalcPhysLaplacian is implemented only for the H1 elements of segment, quadrilateral,
  // hexahedron, triangle, and tetrahedron families; the second derivative of an H1 wedge (or of a
  // higher-order element of a family MFEM does not support) cannot be evaluated, in which case the
  // conduction term is dropped. Linear elements have a zero Laplacian, so the drop is exact there.
  const bool compute_second_derivatives =
      el_T.GetOrder() > 1 &&
      (dynamic_cast<const mfem::H1_HexahedronElement *>(&el_T) != nullptr ||
       dynamic_cast<const mfem::H1_TetrahedronElement *>(&el_T) != nullptr ||
       dynamic_cast<const mfem::H1_QuadrilateralElement *>(&el_T) != nullptr ||
       dynamic_cast<const mfem::H1_TriangleElement *>(&el_T) != nullptr ||
       dynamic_cast<const mfem::H1_SegmentElement *>(&el_T) != nullptr);

  mfem::Vector shape_u(nd_u), lap_T(nd_T);
  // The physical Laplacian is only evaluated for elements that support it. mfem::Vector storage is
  // uninitialized, so it must be zeroed explicitly when it is not: otherwise the conduction term in
  // the strong residual and its Jacobian would be evaluated from garbage.
  if (!compute_second_derivatives)
    lap_T = 0.0;
  mfem::DenseMatrix dshape_u(nd_u, sdim), dshape_T(nd_T, sdim);
  mfem::Vector u(vdim), grad_T(sdim);

  const auto & u_vec = *elfun[_u_block];
  const auto & T_vec = *elfun[_T_block];
  auto & res_T = *elvect[_T_block];

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    el_u.CalcShape(ip, shape_u);
    el_u.CalcPhysDShape(Tr, dshape_u);
    el_T.CalcPhysDShape(Tr, dshape_T);
    if (compute_second_derivatives)
    {
      el_T.CalcPhysLaplacian(Tr, lap_T);
    }

    const mfem::real_t w = ip.weight * Tr.Weight();
    const mfem::real_t rho = _rho.Eval(Tr, ip);
    const mfem::real_t cp = _cp.Eval(Tr, ip);
    const mfem::real_t k = _k.Eval(Tr, ip);
    const mfem::real_t alpha = k / (rho * cp);

    u = 0.0;
    for (const auto c : make_range(vdim))
      for (const auto j : make_range(nd_u))
        u(c) += u_vec(c * nd_u + j) * shape_u(j);

    grad_T = 0.0;
    mfem::real_t lap_T_val = 0.0;
    for (const auto j : make_range(nd_T))
    {
      const mfem::real_t T_j = T_vec(j);
      for (const auto d : make_range(sdim))
        grad_T(d) += T_j * dshape_T(j, d);
      lap_T_val += T_j * lap_T(j);
    }

    mfem::real_t u_sq = 0.0, u_dot_grad_T = 0.0;
    for (const auto c : make_range(sdim))
    {
      u_sq += u(c) * u(c);
      u_dot_grad_T += u(c) * grad_T(c);
    }

    // Strong energy residual, retaining conduction: r_T = rho c_p (u . grad T) - k laplacian(T)
    const mfem::real_t r_T = rho * cp * u_dot_grad_T - k * lap_T_val;

    // Tezduyar-Osawa parameter with the thermal diffusivity in place of the kinematic viscosity
    const mfem::real_t c_conv = 4.0 / (h * h);
    const mfem::real_t c_diff = 16.0 * alpha * alpha / (h * h * h * h);
    const mfem::real_t tau = _tau_scale / std::sqrt(c_conv * u_sq + c_diff + 1e-28);

    // SUPG contribution: \int tau r_T (u . grad w)
    const mfem::real_t w_supg = w * tau;
    for (const auto i : make_range(nd_T))
    {
      mfem::real_t u_dot_grad_phi = 0.0;
      for (const auto d : make_range(sdim))
        u_dot_grad_phi += u(d) * dshape_T(i, d);
      res_T(i) += w_supg * r_T * u_dot_grad_phi;
    }
  }
}

void
INSEnergyStabilizationIntegrator::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement *> & el,
    mfem::ElementTransformation & Tr,
    const mfem::Array<const mfem::Vector *> & elfun,
    const mfem::Array2D<mfem::DenseMatrix *> & elmats)
{
  const auto & el_u = *el[_u_block];
  const auto & el_T = *el[_T_block];
  const int nd_u = el_u.GetDof();
  const int nd_T = el_T.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int vdim = elfun[_u_block]->Size() / nd_u;

  for (const auto r : make_range(elmats.NumRows()))
    for (const auto c : make_range(elmats.NumCols()))
      if (elmats(r, c))
      {
        elmats(r, c)->SetSize(elfun[r]->Size(), elfun[c]->Size());
        (*elmats(r, c)) = 0.0;
      }

  const mfem::real_t h = computeElementSize(el_T, Tr);
  const int order = 3 * std::max(el_u.GetOrder(), el_T.GetOrder()) + Tr.OrderGrad(&el_T);
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el_T.GetGeomType(), order);

  // FiniteElement::CalcPhysLaplacian is implemented only for the H1 elements of segment, quadrilateral,
  // hexahedron, triangle, and tetrahedron families; the second derivative of an H1 wedge (or of a
  // higher-order element of a family MFEM does not support) cannot be evaluated, in which case the
  // conduction term is dropped. Linear elements have a zero Laplacian, so the drop is exact there.
  const bool compute_second_derivatives =
      el_T.GetOrder() > 1 &&
      (dynamic_cast<const mfem::H1_HexahedronElement *>(&el_T) != nullptr ||
       dynamic_cast<const mfem::H1_TetrahedronElement *>(&el_T) != nullptr ||
       dynamic_cast<const mfem::H1_QuadrilateralElement *>(&el_T) != nullptr ||
       dynamic_cast<const mfem::H1_TriangleElement *>(&el_T) != nullptr ||
       dynamic_cast<const mfem::H1_SegmentElement *>(&el_T) != nullptr);

  mfem::Vector shape_u(nd_u), lap_T(nd_T);
  // The physical Laplacian is only evaluated for elements that support it. mfem::Vector storage is
  // uninitialized, so it must be zeroed explicitly when it is not: otherwise the conduction term in
  // the strong residual and its Jacobian would be evaluated from garbage.
  if (!compute_second_derivatives)
    lap_T = 0.0;
  mfem::DenseMatrix dshape_u(nd_u, sdim), dshape_T(nd_T, sdim);
  mfem::Vector u(vdim), grad_T(sdim), u_dot_grad_phi(nd_T), dtau_du(sdim);

  const auto & u_vec = *elfun[_u_block];
  const auto & T_vec = *elfun[_T_block];
  auto & J_TT = *elmats(_T_block, _T_block);
  auto & J_Tu = *elmats(_T_block, _u_block);

  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    el_u.CalcShape(ip, shape_u);
    el_u.CalcPhysDShape(Tr, dshape_u);
    el_T.CalcPhysDShape(Tr, dshape_T);
    if (compute_second_derivatives)
    {
      el_T.CalcPhysLaplacian(Tr, lap_T);
    }

    const mfem::real_t w = ip.weight * Tr.Weight();
    const mfem::real_t rho = _rho.Eval(Tr, ip);
    const mfem::real_t cp = _cp.Eval(Tr, ip);
    const mfem::real_t k = _k.Eval(Tr, ip);
    const mfem::real_t alpha = k / (rho * cp);

    u = 0.0;
    for (const auto c : make_range(vdim))
      for (const auto j : make_range(nd_u))
        u(c) += u_vec(c * nd_u + j) * shape_u(j);

    grad_T = 0.0;
    mfem::real_t lap_T_val = 0.0;
    for (const auto j : make_range(nd_T))
    {
      const mfem::real_t T_j = T_vec(j);
      for (const auto d : make_range(sdim))
        grad_T(d) += T_j * dshape_T(j, d);
      lap_T_val += T_j * lap_T(j);
    }

    mfem::real_t u_sq = 0.0, u_dot_grad_T = 0.0;
    for (const auto c : make_range(sdim))
    {
      u_sq += u(c) * u(c);
      u_dot_grad_T += u(c) * grad_T(c);
    }

    const mfem::real_t r_T = rho * cp * u_dot_grad_T - k * lap_T_val;

    const mfem::real_t c_conv = 4.0 / (h * h);
    const mfem::real_t c_diff = 16.0 * alpha * alpha / (h * h * h * h);
    const mfem::real_t denom = c_conv * u_sq + c_diff + 1e-28;
    const mfem::real_t tau = _tau_scale / std::sqrt(denom);
    // Exact derivative: d(tau)/d(u_c) = -tau * c_conv * u_c / denom
    const mfem::real_t dtau_coeff = -tau * c_conv / denom;
    for (const auto c : make_range(sdim))
      dtau_du(c) = dtau_coeff * u(c);

    for (const auto i : make_range(nd_T))
    {
      u_dot_grad_phi(i) = 0.0;
      for (const auto d : make_range(sdim))
        u_dot_grad_phi(i) += u(d) * dshape_T(i, d);
    }

    // J_TT: d/dT_j [ tau * r_T * (u . grad phi_i) ]
    for (const auto i : make_range(nd_T))
      for (const auto j : make_range(nd_T))
      {
        const mfem::real_t dr_T_dT_j = rho * cp * u_dot_grad_phi(j) - k * lap_T(j);
        J_TT(i, j) += w * tau * dr_T_dT_j * u_dot_grad_phi(i);
      }

    // J_Tu: d/du_{c,j} [ tau * r_T * (u . grad phi_i) ]. The three terms come from dtau/du_{c,j},
    // dr_T/du_{c,j}, and d(u . grad phi_i)/du_{c,j} respectively.
    for (const auto i : make_range(nd_T))
      for (const auto j : make_range(nd_u))
        for (const auto c : make_range(sdim))
          J_Tu(i, c * nd_u + j) +=
              w * shape_u(j) *
              (dtau_du(c) * r_T * u_dot_grad_phi(i) +
               tau * rho * cp * grad_T(c) * u_dot_grad_phi(i) +
               tau * r_T * dshape_T(i, c));
  }
}

} // namespace Moose::MFEM

#endif
