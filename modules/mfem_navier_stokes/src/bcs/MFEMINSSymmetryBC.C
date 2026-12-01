//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSSymmetryBC.h"
#include "MFEMProblem.h"
#include "libmesh/int_range.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSSymmetryBC);

namespace
{
/// Boundary face bilinear integrator for \int_\Gamma \gamma (u \cdot n)(v \cdot n) d\Gamma.
class NormalVelocityPenaltyIntegrator : public mfem::BilinearFormIntegrator
{
public:
  explicit NormalVelocityPenaltyIntegrator(mfem::real_t penalty) : _penalty(penalty) {}

  void AssembleFaceMatrix(const mfem::FiniteElement & el1,
                          const mfem::FiniteElement & /*el2*/,
                          mfem::FaceElementTransformations & Trans,
                          mfem::DenseMatrix & elmat) override
  {
    const int sdim = Trans.GetSpaceDim();
    const bool is_vec = (el1.GetRangeType() == mfem::FiniteElement::VECTOR);
    const int nd = el1.GetDof();
    const int nd_tot = is_vec ? nd : nd * sdim;

    elmat.SetSize(nd_tot, nd_tot);
    elmat = 0.0;

    const int order = 2 * el1.GetOrder() + 2;
    const mfem::IntegrationRule & ir = mfem::IntRules.Get(Trans.GetGeometryType(), order);

    mfem::Vector normal(sdim);
    mfem::Vector shape;
    mfem::DenseMatrix vshape;
    mfem::Vector v_dot_n(nd_tot);

    for (const auto q : make_range(ir.GetNPoints()))
    {
      const mfem::IntegrationPoint & ip = ir.IntPoint(q);
      Trans.SetAllIntPoints(&ip);
      mfem::CalcOrtho(Trans.Jacobian(), normal);
      const mfem::real_t face_w = normal.Norml2();
      normal /= face_w;
      const mfem::real_t w = ip.weight * face_w * _penalty;

      if (is_vec)
      {
        vshape.SetSize(nd, sdim);
        el1.CalcPhysVShape(*Trans.Elem1, vshape);
        for (const auto i : make_range(nd))
        {
          mfem::real_t vn = 0.0;
          for (const auto c : make_range(sdim))
            vn += vshape(i, c) * normal(c);
          v_dot_n(i) = vn;
        }
      }
      else
      {
        shape.SetSize(nd);
        el1.CalcShape(Trans.GetElement1IntPoint(), shape);
        for (const auto c : make_range(sdim))
          for (const auto i : make_range(nd))
            v_dot_n(c * nd + i) = shape(i) * normal(c);
      }

      for (const auto i : make_range(nd_tot))
        for (const auto j : make_range(nd_tot))
          elmat(i, j) += w * v_dot_n(i) * v_dot_n(j);
    }
  }

private:
  const mfem::real_t _penalty;
};
} // namespace

InputParameters
MFEMINSSymmetryBC::validParams()
{
  InputParameters params = MFEMIntegratedBC::validParams();
  params.addClassDescription("Weakly enforces a free-slip / symmetry boundary condition "
                             "($u \\cdot n = 0$) via a normal-velocity penalty term.");
  params.addParam<mfem::real_t>(
      "penalty", 1e6, "Penalty parameter enforcing zero normal velocity on the boundary.");
  return params;
}

MFEMINSSymmetryBC::MFEMINSSymmetryBC(const InputParameters & parameters)
  : MFEMIntegratedBC(parameters), _penalty(getParam<mfem::real_t>("penalty"))
{
}

mfem::BilinearFormIntegrator *
MFEMINSSymmetryBC::createBFIntegrator()
{
  return new NormalVelocityPenaltyIntegrator(_penalty);
}

#endif
