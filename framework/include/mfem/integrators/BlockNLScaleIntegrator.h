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
#include "mfem/miniapps/common/pfem_extras.hpp"
#include "libmesh/restore_warnings.h"

#include "MooseError.h"

namespace Moose::MFEM
{

/// BlockNonlinearFormIntegrator which scales its element/face residuals and Jacobians by a constant
class BlockNLScaleIntegrator : public mfem::BlockNonlinearFormIntegrator
{
private:
  mfem::BlockNonlinearFormIntegrator * _integrator{nullptr};
  mfem::real_t _scale;
  bool _own_integrator;

public:
  BlockNLScaleIntegrator(mfem::BlockNonlinearFormIntegrator * integ,
                         mfem::real_t scale = 1.0,
                         bool own = true)
    : _integrator{integ}, _scale{scale}, _own_integrator{own}
  {
  }

  ~BlockNLScaleIntegrator() override
  {
    if (_own_integrator)
      delete _integrator;
  }

  void SetScale(mfem::real_t scale) { _scale = scale; }

  void AssembleElementVector(const mfem::Array<const mfem::FiniteElement *> & el,
                             mfem::ElementTransformation & Tr,
                             const mfem::Array<const mfem::Vector *> & elfun,
                             const mfem::Array<mfem::Vector *> & elvect) override;

  void AssembleFaceVector(const mfem::Array<const mfem::FiniteElement *> & el1,
                          const mfem::Array<const mfem::FiniteElement *> & el2,
                          mfem::FaceElementTransformations & Tr,
                          const mfem::Array<const mfem::Vector *> & elfun,
                          const mfem::Array<mfem::Vector *> & elvect) override;

  void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement *> & el,
                           mfem::ElementTransformation & Tr,
                           const mfem::Array<const mfem::Vector *> & elfun,
                           const mfem::Array2D<mfem::DenseMatrix *> & elmats) override;

  void AssembleFaceGrad(const mfem::Array<const mfem::FiniteElement *> & el1,
                        const mfem::Array<const mfem::FiniteElement *> & el2,
                        mfem::FaceElementTransformations & Tr,
                        const mfem::Array<const mfem::Vector *> & elfun,
                        const mfem::Array2D<mfem::DenseMatrix *> & elmats) override;

  mfem::real_t GetElementEnergy(const mfem::Array<const mfem::FiniteElement *> & el,
                                mfem::ElementTransformation & Tr,
                                const mfem::Array<const mfem::Vector *> & elfun) override;
};

} // namespace Moose::MFEM

#endif
