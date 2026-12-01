//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "gtest/gtest.h"
#include "CNSFluxUtils.h"
#include "CNSIntegrators.h"
#include "libmesh/int_range.h"
#include <cmath>

using libMesh::make_range;

using namespace Moose::MFEM::CNS;

namespace
{
mfem::Vector
makeState2D(mfem::real_t rho, mfem::real_t ux, mfem::real_t uy, mfem::real_t p, mfem::real_t gamma)
{
  mfem::Vector U(4);
  U(0) = rho;
  U(1) = rho * ux;
  U(2) = rho * uy;
  U(3) = p / (gamma - 1.0) + 0.5 * rho * (ux * ux + uy * uy);
  return U;
}
} // namespace

TEST(MFEMCNSFluxTest, RiemannConsistencyAndConservation)
{
  const mfem::real_t gamma = 1.4;
  const mfem::Vector U_L = makeState2D(1.2, 0.8, -0.3, 1.5, gamma);
  const mfem::Vector U_R = makeState2D(0.7, -0.4, 0.5, 0.9, gamma);

  mfem::Vector n(2), neg_n(2);
  n(0) = 0.6;
  n(1) = 0.8;
  neg_n(0) = -0.6;
  neg_n(1) = -0.8;

  mfem::Vector Fn_L, F_cons, F_LR, F_RL;
  computeNormalEulerFlux(U_L, n, 2, gamma, Fn_L);

  for (auto scheme : {RiemannFluxType::RUSANOV, RiemannFluxType::HLLC, RiemannFluxType::ROE})
  {
    // Consistency: F*(U_L, U_L, n) == F_n(U_L)
    computeRiemannFlux(U_L, U_L, n, 2, gamma, scheme, F_cons);
    for (const auto c : make_range(4))
      EXPECT_NEAR(F_cons(c), Fn_L(c), 1e-12);

    // Conservation: F*(U_L, U_R, n) == -F*(U_R, U_L, -n)
    computeRiemannFlux(U_L, U_R, n, 2, gamma, scheme, F_LR);
    computeRiemannFlux(U_R, U_L, neg_n, 2, gamma, scheme, F_RL);
    for (const auto c : make_range(4))
      EXPECT_NEAR(F_LR(c) + F_RL(c), 0.0, 1e-12);
  }
}

TEST(MFEMCNSFluxTest, ExactEulerVolumeJacobianVsFD)
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
  mfem::L2_FECollection fec(1, 2);
  mfem::FiniteElementSpace fes(&mesh, &fec, 4);

  const mfem::real_t gamma = 1.4;
  CNSEulerVolumeIntegrator integ(gamma);
  const auto & fe = *fes.GetFE(0);
  auto & Tr = *mesh.GetElementTransformation(0);
  const int nd = fe.GetDof();
  const int n = nd * 4;

  mfem::Vector x(n);
  for (const auto i : make_range(nd))
  {
    const mfem::Vector U =
        makeState2D(1.0 + 0.05 * i, 0.5 + 0.02 * i, -0.2 + 0.03 * i, 1.2 + 0.04 * i, gamma);
    for (const auto c : make_range(4))
      x(c * nd + i) = U(c);
  }

  mfem::DenseMatrix J_ex(n, n);
  integ.AssembleElementGrad(fe, Tr, x, J_ex);

  mfem::Vector xp(x), rp(n), rm(n);
  for (const auto j : make_range(n))
  {
    const mfem::real_t eps = 1e-6 * std::max<mfem::real_t>(1.0, std::abs(x(j)));
    xp(j) = x(j) + eps;
    integ.AssembleElementVector(fe, Tr, xp, rp);
    xp(j) = x(j) - eps;
    integ.AssembleElementVector(fe, Tr, xp, rm);
    xp(j) = x(j);
    for (const auto i : make_range(n))
      EXPECT_NEAR(J_ex(i, j), (rp(i) - rm(i)) / (2.0 * eps), 1e-5);
  }
}

TEST(MFEMCNSFluxTest, InteriorFaceJacobianVsFD)
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(2, 1, mfem::Element::QUADRILATERAL);
  mfem::L2_FECollection fec(1, 2);
  mfem::FiniteElementSpace fes(&mesh, &fec, 4);

  int int_face = -1;
  for (const auto f : make_range(mesh.GetNumFaces()))
  {
    auto * Tr = mesh.GetInteriorFaceTransformations(f);
    if (Tr)
    {
      int_face = f;
      break;
    }
  }
  ASSERT_GE(int_face, 0);

  auto * Tr = mesh.GetInteriorFaceTransformations(int_face);
  const auto & fe1 = *fes.GetFE(Tr->Elem1No);
  const auto & fe2 = *fes.GetFE(Tr->Elem2No);
  const int nd1 = fe1.GetDof(), nd2 = fe2.GetDof();
  const int n = (nd1 + nd2) * 4;

  const mfem::real_t gamma = 1.4;
  mfem::Vector x(n);
  const mfem::Vector UL = makeState2D(1.2, 0.6, 0.1, 1.3, gamma);
  const mfem::Vector UR = makeState2D(0.9, 0.3, -0.2, 1.0, gamma);
  for (const auto c : make_range(4))
  {
    for (const auto i : make_range(nd1))
      x(c * nd1 + i) = UL(c);
    for (const auto i : make_range(nd2))
      x(nd1 * 4 + c * nd2 + i) = UR(c);
  }

  for (auto scheme : {RiemannFluxType::RUSANOV, RiemannFluxType::HLLC, RiemannFluxType::ROE})
  {
    CNSEulerFaceFluxIntegrator integ(gamma, scheme);
    mfem::DenseMatrix J_ex(n, n);
    integ.AssembleFaceGrad(fe1, fe2, *Tr, x, J_ex);

    mfem::Vector xp(x), rp(n), rm(n);
    for (const auto j : make_range(n))
    {
      const mfem::real_t eps = 1e-6 * std::max<mfem::real_t>(1.0, std::abs(x(j)));
      xp(j) = x(j) + eps;
      integ.AssembleFaceVector(fe1, fe2, *Tr, xp, rp);
      xp(j) = x(j) - eps;
      integ.AssembleFaceVector(fe1, fe2, *Tr, xp, rm);
      xp(j) = x(j);
      for (const auto i : make_range(n))
        EXPECT_NEAR(J_ex(i, j), (rp(i) - rm(i)) / (2.0 * eps), 1e-5);
    }
  }
}

#endif
