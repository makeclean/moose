//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "INSConvectionIntegrator.h"
#include "libmesh/int_range.h"

using libMesh::make_range;

namespace Moose::MFEM
{

void
INSConvectionIntegrator::AssembleElementVector(const mfem::FiniteElement & el,
                                               mfem::ElementTransformation & Tr,
                                               const mfem::Vector & elfun,
                                               mfem::Vector & elvect)
{
  const int nd = el.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int vdim = elfun.Size() / nd;

  elvect.SetSize(nd * vdim);
  elvect = 0.0;

  _shape.SetSize(nd);
  _dshape.SetSize(nd, sdim);

  const mfem::IntegrationRule * ir = IntRule;
  if (!ir)
  {
    const int order = 3 * el.GetOrder() + Tr.OrderGrad(&el);
    ir = &mfem::IntRules.Get(el.GetGeomType(), order);
  }

  mfem::Vector u(vdim);
  mfem::DenseMatrix grad_u(vdim, sdim);
  mfem::Vector conv(vdim);

  for (const auto q : make_range(ir->GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir->IntPoint(q);
    Tr.SetIntPoint(&ip);
    el.CalcShape(ip, _shape);
    el.CalcPhysDShape(Tr, _dshape);

    const mfem::real_t w = ip.weight * Tr.Weight() * _rho.Eval(Tr, ip);

    // Evaluate u and grad(u) at quadrature point (by-nodes ordering: c * nd + j)
    u = 0.0;
    grad_u = 0.0;
    for (const auto c : make_range(vdim))
      for (const auto j : make_range(nd))
      {
        const mfem::real_t u_cj = elfun(c * nd + j);
        u(c) += u_cj * _shape(j);
        for (const auto d : make_range(sdim))
          grad_u(c, d) += u_cj * _dshape(j, d);
      }

    // conv_c = \sum_d u_d * \partial_d u_c
    conv = 0.0;
    for (const auto c : make_range(vdim))
      for (const auto d : make_range(sdim))
        conv(c) += u(d) * grad_u(c, d);

    for (const auto c : make_range(vdim))
      for (const auto i : make_range(nd))
        elvect(c * nd + i) += w * conv(c) * _shape(i);
  }
}

void
INSConvectionIntegrator::AssembleElementGrad(const mfem::FiniteElement & el,
                                             mfem::ElementTransformation & Tr,
                                             const mfem::Vector & elfun,
                                             mfem::DenseMatrix & elmat)
{
  const int nd = el.GetDof();
  const int sdim = Tr.GetSpaceDim();
  const int vdim = elfun.Size() / nd;

  elmat.SetSize(nd * vdim, nd * vdim);
  elmat = 0.0;

  _shape.SetSize(nd);
  _dshape.SetSize(nd, sdim);

  const mfem::IntegrationRule * ir = IntRule;
  if (!ir)
  {
    const int order = 3 * el.GetOrder() + Tr.OrderGrad(&el);
    ir = &mfem::IntRules.Get(el.GetGeomType(), order);
  }

  mfem::Vector u(vdim);
  mfem::DenseMatrix grad_u(vdim, sdim);

  for (const auto q : make_range(ir->GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir->IntPoint(q);
    Tr.SetIntPoint(&ip);
    el.CalcShape(ip, _shape);
    el.CalcPhysDShape(Tr, _dshape);

    const mfem::real_t w = ip.weight * Tr.Weight() * _rho.Eval(Tr, ip);

    u = 0.0;
    grad_u = 0.0;
    for (const auto c : make_range(vdim))
      for (const auto j : make_range(nd))
      {
        const mfem::real_t u_cj = elfun(c * nd + j);
        u(c) += u_cj * _shape(j);
        for (const auto d : make_range(sdim))
          grad_u(c, d) += u_cj * _dshape(j, d);
      }

    for (const auto i : make_range(nd))
      for (const auto j : make_range(nd))
      {
        mfem::real_t u_dot_grad_phi_j = 0.0;
        for (const auto d : make_range(sdim))
          u_dot_grad_phi_j += u(d) * _dshape(j, d);

        const mfem::real_t w_phi_i = w * _shape(i);
        for (const auto c1 : make_range(vdim))
        {
          // ((u \cdot \nabla) \delta u)_{c1} * v_{c1}
          elmat(c1 * nd + i, c1 * nd + j) += w_phi_i * u_dot_grad_phi_j;
          // ((\delta u \cdot \nabla) u)_{c1} * v_{c1}
          for (const auto c2 : make_range(sdim))
            elmat(c1 * nd + i, c2 * nd + j) += w_phi_i * grad_u(c1, c2) * _shape(j);
        }
      }
  }
}

} // namespace Moose::MFEM

#endif
