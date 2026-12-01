//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "INSTractionViscousIntegrator.h"
#include "libmesh/int_range.h"

using libMesh::make_range;

namespace Moose::MFEM
{

void
INSTractionViscousIntegrator::AssembleElementMatrix(const mfem::FiniteElement & el,
                                                    mfem::ElementTransformation & Trans,
                                                    mfem::DenseMatrix & elmat)
{
  const int nd = el.GetDof();
  const int dim = el.GetDim();
  const int sdim = Trans.GetSpaceDim();

  elmat.SetSize(nd * sdim, nd * sdim);
  elmat = 0.0;

  _dshape.SetSize(nd, sdim);

  const mfem::IntegrationRule * ir = IntRule;
  if (!ir)
  {
    const int order = 2 * el.GetOrder() + Trans.OrderGrad(&el);
    ir = &mfem::IntRules.Get(el.GetGeomType(), order);
  }

  for (const auto q : make_range(ir->GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir->IntPoint(q);
    Trans.SetIntPoint(&ip);
    el.CalcPhysDShape(Trans, _dshape);

    const mfem::real_t w = ip.weight * Trans.Weight() * _mu.Eval(Trans, ip);

    // Assemble \int \mu (\nabla u + (\nabla u)^T) : \nabla v
    // In by-nodes ordering: DoF (c * nd + i) is component c, basis i.
    for (const auto i : make_range(nd))
      for (const auto j : make_range(nd))
      {
        mfem::real_t dot_grad = 0.0;
        for (const auto d : make_range(dim))
          dot_grad += _dshape(i, d) * _dshape(j, d);

        for (const auto c1 : make_range(sdim))
        {
          // Laplace part: \mu (\nabla u_{c1} \cdot \nabla v_{c1})
          elmat(c1 * nd + i, c1 * nd + j) += w * dot_grad;
          // Transpose part: \mu (\partial_{c1} u_{c2}) (\partial_{c2} v_{c1})
          for (const auto c2 : make_range(sdim))
            elmat(c1 * nd + i, c2 * nd + j) += w * _dshape(i, c2) * _dshape(j, c1);
        }
      }
  }
}

} // namespace Moose::MFEM

#endif
