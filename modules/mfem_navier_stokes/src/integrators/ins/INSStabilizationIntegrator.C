//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "INSStabilizationIntegrator.h"
#include "libmesh/int_range.h"
#include <cmath>

namespace Moose::MFEM
{

namespace
{
/// Compute characteristic element length h_e = (Vol)^{1/dim} from element transformation.
mfem::real_t
computeElementSize(const mfem::FiniteElement & el, mfem::ElementTransformation & Tr)
{
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el.GetGeomType(), Tr.OrderW());
  mfem::real_t vol = 0.0;
  for (const auto q : make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    vol += ip.weight * Tr.Weight();
  }
  return std::pow(std::max(vol, 1e-30), 1.0 / static_cast<mfem::real_t>(el.GetDim()));
}
} // namespace

void
INSStabilizationIntegrator::AssembleElementVector(
    const mfem::Array<const mfem::FiniteElement *> & el,
    mfem::ElementTransformation & Tr,
    const mfem::Array<const mfem::Vector *> & elfun,
    const mfem::Array<mfem::Vector *> & elvect)
{
  const auto & el_u = *el[_u_block];
  const auto & el_p = *el[_p_block];
  const int nd_u = el_u.GetDof();
  const int nd_p = el_p.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int vdim = elfun[_u_block]->Size() / nd_u;

  for (const auto b : make_range(elvect.Size()))
    if (elvect[b])
    {
      elvect[b]->SetSize(elfun[b]->Size());
      (*elvect[b]) = 0.0;
    }

  const mfem::real_t h = computeElementSize(el_u, Tr);
  const mfem::IntegrationRule * ir = IntRule;
  if (!ir)
  {
    const int order = 3 * std::max(el_u.GetOrder(), el_p.GetOrder()) + Tr.OrderGrad(&el_u);
    ir = &mfem::IntRules.Get(el_u.GetGeomType(), order);
  }

  mfem::Vector shape_u(nd_u);
  mfem::DenseMatrix dshape_u(nd_u, sdim), dshape_p(nd_p, sdim);
  mfem::Vector u(vdim), grad_p(sdim), r_m(sdim);
  mfem::DenseMatrix grad_u(vdim, sdim);

  const auto & u_vec = *elfun[_u_block];
  const auto & p_vec = *elfun[_p_block];
  auto & res_u = *elvect[_u_block];
  auto & res_p = *elvect[_p_block];

  for (const auto q : make_range(ir->GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir->IntPoint(q);
    Tr.SetIntPoint(&ip);
    el_u.CalcShape(ip, shape_u);
    el_u.CalcPhysDShape(Tr, dshape_u);
    el_p.CalcPhysDShape(Tr, dshape_p);

    const mfem::real_t w = ip.weight * Tr.Weight();
    const mfem::real_t rho = _rho.Eval(Tr, ip);
    const mfem::real_t mu = _mu.Eval(Tr, ip);
    const mfem::real_t nu = mu / rho;

    u = 0.0;
    grad_u = 0.0;
    for (const auto c : make_range(vdim))
      for (const auto j : make_range(nd_u))
      {
        const mfem::real_t val = u_vec(c * nd_u + j);
        u(c) += val * shape_u(j);
        for (const auto d : make_range(sdim))
          grad_u(c, d) += val * dshape_u(j, d);
      }

    grad_p = 0.0;
    for (const auto j : make_range(nd_p))
      for (const auto d : make_range(sdim))
        grad_p(d) += p_vec(j) * dshape_p(j, d);

    // Strong momentum residual (convection + pressure gradient): r_m = \rho (u \cdot \nabla) u + \nabla p
    mfem::real_t u_sq = 0.0;
    mfem::real_t div_u = 0.0;
    for (const auto c : make_range(sdim))
    {
      u_sq += u(c) * u(c);
      div_u += grad_u(c, c);
      mfem::real_t conv_c = 0.0;
      for (const auto d : make_range(sdim))
        conv_c += u(d) * grad_u(c, d);
      r_m(c) = rho * conv_c + grad_p(c);
    }

    // Tezduyar-Osawa stabilization parameter tau = tau_scale / sqrt((2|u|/h)^2 + (4*nu/h^2)^2)
    const mfem::real_t c_conv = 4.0 / (h * h);
    const mfem::real_t c_visc = 16.0 * nu * nu / (h * h * h * h);
    const mfem::real_t tau = _tau_scale / std::sqrt(c_conv * u_sq + c_visc + 1e-28);

    // PSPG contribution to continuity equation: -\int (tau / rho) r_m \cdot \nabla q
    // Negative sign matches the symmetric saddle-point continuity equation -(\nabla \cdot u, q) = 0
    if (_enable_pspg)
    {
      const mfem::real_t w_pspg = -w * (tau / rho);
      for (const auto i : make_range(nd_p))
      {
        mfem::real_t dot = 0.0;
        for (const auto d : make_range(sdim))
          dot += r_m(d) * dshape_p(i, d);
        res_p(i) += w_pspg * dot;
      }
    }

    // SUPG contribution to momentum equation: \int tau r_m \cdot ((u \cdot \nabla) v)
    if (_enable_supg)
    {
      const mfem::real_t w_supg = w * tau;
      for (const auto i : make_range(nd_u))
      {
        mfem::real_t u_dot_grad_phi = 0.0;
        for (const auto d : make_range(sdim))
          u_dot_grad_phi += u(d) * dshape_u(i, d);
        for (const auto c : make_range(sdim))
          res_u(c * nd_u + i) += w_supg * r_m(c) * u_dot_grad_phi;
      }
    }

    // LSIC / grad-div stabilization: \int lsic_scale * rho * (\nabla \cdot u)(\nabla \cdot v)
    if (_lsic_scale > 0.0)
    {
      const mfem::real_t w_lsic = w * _lsic_scale * rho * div_u;
      for (const auto i : make_range(nd_u))
        for (const auto c : make_range(sdim))
          res_u(c * nd_u + i) += w_lsic * dshape_u(i, c);
    }
  }
}

void
INSStabilizationIntegrator::AssembleElementGrad(
    const mfem::Array<const mfem::FiniteElement *> & el,
    mfem::ElementTransformation & Tr,
    const mfem::Array<const mfem::Vector *> & elfun,
    const mfem::Array2D<mfem::DenseMatrix *> & elmats)
{
  const auto & el_u = *el[_u_block];
  const auto & el_p = *el[_p_block];
  const int nd_u = el_u.GetDof();
  const int nd_p = el_p.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int vdim = elfun[_u_block]->Size() / nd_u;

  for (const auto r : make_range(elmats.NumRows()))
    for (const auto c : make_range(elmats.NumCols()))
      if (elmats(r, c))
      {
        elmats(r, c)->SetSize(elfun[r]->Size(), elfun[c]->Size());
        (*elmats(r, c)) = 0.0;
      }

  const mfem::real_t h = computeElementSize(el_u, Tr);
  const mfem::IntegrationRule * ir = IntRule;
  if (!ir)
  {
    const int order = 3 * std::max(el_u.GetOrder(), el_p.GetOrder()) + Tr.OrderGrad(&el_u);
    ir = &mfem::IntRules.Get(el_u.GetGeomType(), order);
  }

  mfem::Vector shape_u(nd_u);
  mfem::DenseMatrix dshape_u(nd_u, sdim), dshape_p(nd_p, sdim);
  mfem::Vector u(vdim), grad_p(sdim), r_m(sdim), dtau_du(sdim);
  mfem::DenseMatrix grad_u(vdim, sdim);

  const auto & u_vec = *elfun[_u_block];
  const auto & p_vec = *elfun[_p_block];
  auto & J_uu = *elmats(_u_block, _u_block);
  auto & J_up = *elmats(_u_block, _p_block);
  auto & J_pu = *elmats(_p_block, _u_block);
  auto & J_pp = *elmats(_p_block, _p_block);

  for (const auto q : make_range(ir->GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir->IntPoint(q);
    Tr.SetIntPoint(&ip);
    el_u.CalcShape(ip, shape_u);
    el_u.CalcPhysDShape(Tr, dshape_u);
    el_p.CalcPhysDShape(Tr, dshape_p);

    const mfem::real_t w = ip.weight * Tr.Weight();
    const mfem::real_t rho = _rho.Eval(Tr, ip);
    const mfem::real_t mu = _mu.Eval(Tr, ip);
    const mfem::real_t nu = mu / rho;

    u = 0.0;
    grad_u = 0.0;
    for (const auto c : make_range(vdim))
      for (const auto j : make_range(nd_u))
      {
        const mfem::real_t val = u_vec(c * nd_u + j);
        u(c) += val * shape_u(j);
        for (const auto d : make_range(sdim))
          grad_u(c, d) += val * dshape_u(j, d);
      }

    grad_p = 0.0;
    for (const auto j : make_range(nd_p))
      for (const auto d : make_range(sdim))
        grad_p(d) += p_vec(j) * dshape_p(j, d);

    mfem::real_t u_sq = 0.0;
    for (const auto c : make_range(sdim))
    {
      u_sq += u(c) * u(c);
      mfem::real_t conv_c = 0.0;
      for (const auto d : make_range(sdim))
        conv_c += u(d) * grad_u(c, d);
      r_m(c) = rho * conv_c + grad_p(c);
    }

    const mfem::real_t c_conv = 4.0 / (h * h);
    const mfem::real_t c_visc = 16.0 * nu * nu / (h * h * h * h);
    const mfem::real_t denom = c_conv * u_sq + c_visc + 1e-28;
    const mfem::real_t tau = _tau_scale / std::sqrt(denom);
    // Exact derivative: d(tau)/d(u_k) = -tau * c_conv * u_k / denom
    const mfem::real_t dtau_coeff = -tau * c_conv / denom;
    for (const auto k : make_range(sdim))
      dtau_du(k) = dtau_coeff * u(k);

    if (_enable_pspg)
    {
      // J_pp: -\int (tau / rho) \nabla \delta p \cdot \nabla q
      const mfem::real_t w_pspg = -w * (tau / rho);
      for (const auto i : make_range(nd_p))
        for (const auto j : make_range(nd_p))
        {
          mfem::real_t dot = 0.0;
          for (const auto d : make_range(sdim))
            dot += dshape_p(i, d) * dshape_p(j, d);
          J_pp(i, j) += w_pspg * dot;
        }

      // J_pu: -\int (1/rho) [ dtau * (r_m \cdot \nabla q) + tau * (dr_m \cdot \nabla q) ]
      for (const auto i : make_range(nd_p))
      {
        mfem::real_t rm_dot_dq = 0.0;
        for (const auto d : make_range(sdim))
          rm_dot_dq += r_m(d) * dshape_p(i, d);

        for (const auto j : make_range(nd_u))
        {
          mfem::real_t u_dot_dphi_j = 0.0;
          for (const auto d : make_range(sdim))
            u_dot_dphi_j += u(d) * dshape_u(j, d);

          for (const auto c2 : make_range(sdim))
          {
            // Term 1: -(w / rho) * (dtau_du(c2) * shape_u(j)) * (r_m \cdot \nabla q_i)
            mfem::real_t val = -(w / rho) * dtau_du(c2) * shape_u(j) * rm_dot_dq;
            // Term 2: -w * tau * [ ((u \cdot \nabla \phi_j) * \partial_{c2} q_i)
            //                    + \sum_c (\phi_j * \partial_{c2} u_c * \partial_c q_i) ]
            mfem::real_t dconv_dot_dq = u_dot_dphi_j * dshape_p(i, c2);
            for (const auto c1 : make_range(sdim))
              dconv_dot_dq += shape_u(j) * grad_u(c1, c2) * dshape_p(i, c1);
            val -= w * tau * dconv_dot_dq;

            J_pu(i, c2 * nd_u + j) += val;
          }
        }
      }
    }

    if (_enable_supg)
    {
      // J_up: \int tau (\nabla \delta p) \cdot ((u \cdot \nabla) v)
      for (const auto i : make_range(nd_u))
      {
        mfem::real_t u_dot_dphi_i = 0.0;
        for (const auto d : make_range(sdim))
          u_dot_dphi_i += u(d) * dshape_u(i, d);

        for (const auto j : make_range(nd_p))
          for (const auto c1 : make_range(sdim))
            J_up(c1 * nd_u + i, j) += w * tau * dshape_p(j, c1) * u_dot_dphi_i;

        // J_uu: d/du [ tau * r_m(c1) * (u \cdot \nabla \phi_i) ]
        for (const auto j : make_range(nd_u))
        {
          mfem::real_t u_dot_dphi_j = 0.0;
          for (const auto d : make_range(sdim))
            u_dot_dphi_j += u(d) * dshape_u(j, d);

          for (const auto c1 : make_range(sdim))
          {
            // From dr_m(c1)/du_{c1,j}: rho * u_dot_dphi_j
            J_uu(c1 * nd_u + i, c1 * nd_u + j) += w * tau * rho * u_dot_dphi_j * u_dot_dphi_i;

            for (const auto c2 : make_range(sdim))
            {
              // From dtau/du_{c2,j}: dtau_du(c2) * shape_u(j) * r_m(c1) * u_dot_dphi_i
              // From dr_m(c1)/du_{c2,j}: rho * shape_u(j) * grad_u(c1, c2) * tau * u_dot_dphi_i
              // From d(u \cdot \nabla \phi_i)/du_{c2,j}: tau * r_m(c1) * shape_u(j) * dshape_u(i, c2)
              const mfem::real_t val =
                  w * shape_u(j) *
                  (dtau_du(c2) * r_m(c1) * u_dot_dphi_i +
                   tau * rho * grad_u(c1, c2) * u_dot_dphi_i +
                   tau * r_m(c1) * dshape_u(i, c2));
              J_uu(c1 * nd_u + i, c2 * nd_u + j) += val;
            }
          }
        }
      }
    }

    if (_lsic_scale > 0.0)
    {
      const mfem::real_t w_lsic = w * _lsic_scale * rho;
      for (const auto i : make_range(nd_u))
        for (const auto j : make_range(nd_u))
          for (const auto c1 : make_range(sdim))
            for (const auto c2 : make_range(sdim))
              J_uu(c1 * nd_u + i, c2 * nd_u + j) += w_lsic * dshape_u(i, c1) * dshape_u(j, c2);
    }
  }
}

} // namespace Moose::MFEM

#endif
