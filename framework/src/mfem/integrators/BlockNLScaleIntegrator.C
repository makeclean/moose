//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "BlockNLScaleIntegrator.h"
#include "libmesh/int_range.h"

namespace Moose::MFEM
{

void
BlockNLScaleIntegrator::AssembleElementVector(const mfem::Array<const mfem::FiniteElement *> & el,
                                              mfem::ElementTransformation & Tr,
                                              const mfem::Array<const mfem::Vector *> & elfun,
                                              const mfem::Array<mfem::Vector *> & elvect)
{
  _integrator->AssembleElementVector(el, Tr, elfun, elvect);
  for (const auto i : make_range(elvect.Size()))
    if (elvect[i])
      (*elvect[i]) *= _scale;
}

void
BlockNLScaleIntegrator::AssembleFaceVector(const mfem::Array<const mfem::FiniteElement *> & el1,
                                           const mfem::Array<const mfem::FiniteElement *> & el2,
                                           mfem::FaceElementTransformations & Tr,
                                           const mfem::Array<const mfem::Vector *> & elfun,
                                           const mfem::Array<mfem::Vector *> & elvect)
{
  _integrator->AssembleFaceVector(el1, el2, Tr, elfun, elvect);
  for (const auto i : make_range(elvect.Size()))
    if (elvect[i])
      (*elvect[i]) *= _scale;
}

void
BlockNLScaleIntegrator::AssembleElementGrad(const mfem::Array<const mfem::FiniteElement *> & el,
                                            mfem::ElementTransformation & Tr,
                                            const mfem::Array<const mfem::Vector *> & elfun,
                                            const mfem::Array2D<mfem::DenseMatrix *> & elmats)
{
  _integrator->AssembleElementGrad(el, Tr, elfun, elmats);
  for (const auto i : make_range(elmats.NumRows()))
    for (const auto j : make_range(elmats.NumCols()))
      if (elmats(i, j))
        (*elmats(i, j)) *= _scale;
}

void
BlockNLScaleIntegrator::AssembleFaceGrad(const mfem::Array<const mfem::FiniteElement *> & el1,
                                         const mfem::Array<const mfem::FiniteElement *> & el2,
                                         mfem::FaceElementTransformations & Tr,
                                         const mfem::Array<const mfem::Vector *> & elfun,
                                         const mfem::Array2D<mfem::DenseMatrix *> & elmats)
{
  _integrator->AssembleFaceGrad(el1, el2, Tr, elfun, elmats);
  for (const auto i : make_range(elmats.NumRows()))
    for (const auto j : make_range(elmats.NumCols()))
      if (elmats(i, j))
        (*elmats(i, j)) *= _scale;
}

mfem::real_t
BlockNLScaleIntegrator::GetElementEnergy(const mfem::Array<const mfem::FiniteElement *> & el,
                                         mfem::ElementTransformation & Tr,
                                         const mfem::Array<const mfem::Vector *> & elfun)
{
  return _scale * _integrator->GetElementEnergy(el, Tr, elfun);
}

} // namespace Moose::MFEM

#endif
