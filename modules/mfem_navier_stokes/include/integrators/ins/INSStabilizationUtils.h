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
#include "libmesh/int_range.h"
#include <algorithm>
#include <cmath>

namespace Moose::MFEM
{

/// Compute the characteristic element length h_e = (Vol)^{1/dim} from the element transformation.
inline mfem::real_t
computeElementSize(const mfem::FiniteElement & el, mfem::ElementTransformation & Tr)
{
  const mfem::IntegrationRule & ir = mfem::IntRules.Get(el.GetGeomType(), Tr.OrderW());
  mfem::real_t vol = 0.0;
  for (const auto q : libMesh::make_range(ir.GetNPoints()))
  {
    const mfem::IntegrationPoint & ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);
    vol += ip.weight * Tr.Weight();
  }
  return std::pow(std::max(vol, 1e-30), 1.0 / static_cast<mfem::real_t>(el.GetDim()));
}

} // namespace Moose::MFEM

#endif
