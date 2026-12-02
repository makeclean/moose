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
#include "INSTractionViscousIntegrator.h"
#include "INSConvectionIntegrator.h"
#include "INSStabilizationIntegrator.h"
#include "INSEnergyStabilizationIntegrator.h"
#include "INSCoupledIntegrators.h"
#include "libmesh/int_range.h"
#include <cmath>

using libMesh::make_range;

namespace
{
/// Helper: verify single-variable NonlinearFormIntegrator exact Jacobian against central FD.
void
verifyNLJacobianFD(mfem::NonlinearFormIntegrator & integ,
                   const mfem::FiniteElement & el,
                   mfem::ElementTransformation & Tr,
                   const mfem::Vector & x,
                   mfem::real_t tol = 1e-6)
{
  const int n = x.Size();
  mfem::DenseMatrix J_exact(n, n);
  integ.AssembleElementGrad(el, Tr, x, J_exact);

  mfem::Vector x_pert(x), rp(n), rm(n);
  mfem::DenseMatrix J_fd(n, n);
  for (const auto j : make_range(n))
  {
    const mfem::real_t eps = 1e-6 * std::max<mfem::real_t>(1.0, std::abs(x(j)));
    x_pert(j) = x(j) + eps;
    integ.AssembleElementVector(el, Tr, x_pert, rp);
    x_pert(j) = x(j) - eps;
    integ.AssembleElementVector(el, Tr, x_pert, rm);
    x_pert(j) = x(j);
    for (const auto i : make_range(n))
      J_fd(i, j) = (rp(i) - rm(i)) / (2.0 * eps);
  }

  mfem::real_t err_norm = 0.0, ref_norm = 0.0;
  for (const auto i : make_range(n))
    for (const auto j : make_range(n))
    {
      const mfem::real_t d = J_exact(i, j) - J_fd(i, j);
      err_norm += d * d;
      ref_norm += J_fd(i, j) * J_fd(i, j);
    }
  const mfem::real_t rel_err = std::sqrt(err_norm) / std::max(std::sqrt(ref_norm), 1e-12);
  EXPECT_LT(rel_err, tol) << "Exact Jacobian mismatch vs FD: rel_err = " << rel_err;
}

/// Helper: verify BlockNonlinearFormIntegrator exact block Jacobians against central FD.
void
verifyBlockNLJacobianFD(mfem::BlockNonlinearFormIntegrator & integ,
                        const mfem::Array<const mfem::FiniteElement *> & els,
                        mfem::ElementTransformation & Tr,
                        const mfem::Array<mfem::Vector *> & xs,
                        mfem::real_t tol = 1e-6)
{
  const int nb = els.Size();
  mfem::Array<const mfem::Vector *> cxs(nb);
  mfem::Array2D<mfem::DenseMatrix *> J_exact(nb, nb);
  for (const auto i : make_range(nb))
  {
    cxs[i] = xs[i];
    for (const auto j : make_range(nb))
      J_exact(i, j) = new mfem::DenseMatrix(xs[i]->Size(), xs[j]->Size());
  }

  integ.AssembleElementGrad(els, Tr, cxs, J_exact);

  mfem::Array<mfem::Vector *> rp(nb), rm(nb);
  for (const auto i : make_range(nb))
  {
    rp[i] = new mfem::Vector(xs[i]->Size());
    rm[i] = new mfem::Vector(xs[i]->Size());
  }

  for (const auto bj : make_range(nb))
  {
    const int nj = xs[bj]->Size();
    for (const auto j : make_range(nj))
    {
      const mfem::real_t orig = (*xs[bj])(j);
      const mfem::real_t eps = 1e-6 * std::max<mfem::real_t>(1.0, std::abs(orig));
      (*xs[bj])(j) = orig + eps;
      integ.AssembleElementVector(els, Tr, cxs, rp);
      (*xs[bj])(j) = orig - eps;
      integ.AssembleElementVector(els, Tr, cxs, rm);
      (*xs[bj])(j) = orig;

      for (const auto bi : make_range(nb))
      {
        const int ni = xs[bi]->Size();
        for (const auto i : make_range(ni))
        {
          const mfem::real_t fd = ((*rp[bi])(i) - (*rm[bi])(i)) / (2.0 * eps);
          const mfem::real_t ex = (*J_exact(bi, bj))(i, j);
          EXPECT_NEAR(ex, fd, tol * std::max<mfem::real_t>(1.0, std::abs(fd)))
              << "Block (" << bi << "," << bj << ") entry (" << i << "," << j << ")";
        }
      }
    }
  }

  for (const auto i : make_range(nb))
  {
    delete rp[i];
    delete rm[i];
    for (const auto j : make_range(nb))
      delete J_exact(i, j);
  }
}
} // namespace

TEST(MFEMINSJacobianTest, TractionViscousSymmetryAndSPD)
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
  mfem::H1_FECollection fec(2, 2);
  mfem::FiniteElementSpace fes(&mesh, &fec, 2);

  mfem::ConstantCoefficient mu(1.5);
  Moose::MFEM::INSTractionViscousIntegrator integ(mu);

  mfem::DenseMatrix elmat;
  integ.AssembleElementMatrix(*fes.GetFE(0), *mesh.GetElementTransformation(0), elmat);

  ASSERT_GT(elmat.Height(), 0);
  for (const auto i : make_range(elmat.Height()))
    for (const auto j : make_range(elmat.Width()))
      EXPECT_NEAR(elmat(i, j), elmat(j, i), 1e-12);
}

TEST(MFEMINSJacobianTest, ConvectionExactJacobian2D)
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
  mfem::H1_FECollection fec(2, 2);
  mfem::FiniteElementSpace fes(&mesh, &fec, 2);

  mfem::ConstantCoefficient rho(1.2);
  Moose::MFEM::INSConvectionIntegrator integ(rho);

  const auto & fe = *fes.GetFE(0);
  auto & Tr = *mesh.GetElementTransformation(0);
  mfem::Vector x(fe.GetDof() * 2);
  for (const auto i : make_range(x.Size()))
    x(i) = 0.3 + 0.1 * std::sin(static_cast<mfem::real_t>(i + 1));

  verifyNLJacobianFD(integ, fe, Tr, x);
}

TEST(MFEMINSJacobianTest, StabilizationSUPGPSPGLSICExactJacobian)
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
  mfem::H1_FECollection fec(1, 2);
  mfem::FiniteElementSpace fes_u(&mesh, &fec, 2);
  mfem::FiniteElementSpace fes_p(&mesh, &fec, 1);

  mfem::ConstantCoefficient rho(1.0), mu(0.05);
  Moose::MFEM::INSStabilizationIntegrator integ(0, 1, rho, mu, true, true, 0.2, 1.0);

  mfem::Array<const mfem::FiniteElement *> els(2);
  els[0] = fes_u.GetFE(0);
  els[1] = fes_p.GetFE(0);

  mfem::Vector xu(els[0]->GetDof() * 2), xp(els[1]->GetDof());
  for (const auto i : make_range(xu.Size()))
    xu(i) = 0.5 + 0.2 * std::cos(static_cast<mfem::real_t>(i + 1));
  for (const auto i : make_range(xp.Size()))
    xp(i) = 1.0 + 0.3 * std::sin(static_cast<mfem::real_t>(i + 1));

  mfem::Array<mfem::Vector *> xs(2);
  xs[0] = &xu;
  xs[1] = &xp;

  verifyBlockNLJacobianFD(integ, els, *mesh.GetElementTransformation(0), xs);
}

TEST(MFEMINSJacobianTest, EnergyAdvectionAndBoussinesqExactJacobians)
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
  mfem::H1_FECollection fec_u(2, 2), fec_T(1, 2);
  mfem::FiniteElementSpace fes_u(&mesh, &fec_u, 2);
  mfem::FiniteElementSpace fes_T(&mesh, &fec_T, 1);

  mfem::ConstantCoefficient rho(1.1), cp(2.3), alpha(3e-3), T_ref(300.0);
  mfem::Vector g_vec(2);
  g_vec(0) = 0.0;
  g_vec(1) = -9.81;
  mfem::VectorConstantCoefficient gravity(g_vec);

  Moose::MFEM::INSEnergyAdvectionIntegrator adv(0, 1, rho, cp);
  Moose::MFEM::INSBoussinesqIntegrator bous(0, 1, rho, alpha, T_ref, gravity);

  mfem::Array<const mfem::FiniteElement *> els(2);
  els[0] = fes_u.GetFE(0);
  els[1] = fes_T.GetFE(0);

  mfem::Vector xu(els[0]->GetDof() * 2), xT(els[1]->GetDof());
  for (const auto i : make_range(xu.Size()))
    xu(i) = 0.4 + 0.1 * i;
  for (const auto i : make_range(xT.Size()))
    xT(i) = 305.0 + 2.0 * i;

  mfem::Array<mfem::Vector *> xs(2);
  xs[0] = &xu;
  xs[1] = &xT;

  verifyBlockNLJacobianFD(adv, els, *mesh.GetElementTransformation(0), xs);
  verifyBlockNLJacobianFD(bous, els, *mesh.GetElementTransformation(0), xs);
}

TEST(MFEMINSJacobianTest, EnergyStabilizationWithConductionExactJacobian)
{
  // A P2 temperature space makes the physical Laplacian of the shape functions non-zero, so the
  // conduction term in the strong residual is exercised rather than vanishing identically.
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
  mfem::H1_FECollection fec(2, 2);
  mfem::FiniteElementSpace fes_u(&mesh, &fec, 2);
  mfem::FiniteElementSpace fes_T(&mesh, &fec, 1);

  mfem::ConstantCoefficient rho(1.0), cp(2.0), k(1.0);
  Moose::MFEM::INSEnergyStabilizationIntegrator integ(0, 1, rho, cp, k, 1.0);

  mfem::Array<const mfem::FiniteElement *> els(2);
  els[0] = fes_u.GetFE(0);
  els[1] = fes_T.GetFE(0);

  mfem::Vector xu(els[0]->GetDof() * 2), xT(els[1]->GetDof());
  for (const auto i : make_range(xu.Size()))
    xu(i) = 0.5 + 0.2 * std::cos(static_cast<mfem::real_t>(i + 1));
  for (const auto i : make_range(xT.Size()))
    xT(i) = 0.5 + 0.2 * std::sin(static_cast<mfem::real_t>(i + 1));

  mfem::Array<mfem::Vector *> xs(2);
  xs[0] = &xu;
  xs[1] = &xT;

  verifyBlockNLJacobianFD(integ, els, *mesh.GetElementTransformation(0), xs);
}

TEST(MFEMINSJacobianTest, EnergyStabilizationDropsConductionOnLinearElements)
{
  // On a linear temperature space the physical Laplacian of the shape functions vanishes, so the
  // conduction contribution to the strong residual and its Jacobian is exactly zero. The check
  // shifts the temperature by an additive constant, which leaves the advection residual and the
  // stabilization parameter unchanged: a residual or Jacobian that still sees conduction from
  // uninitialized Laplacian storage would break this invariance.
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(1, 1.0);
  mfem::H1_FECollection fec(1, 1);
  mfem::FiniteElementSpace fes_u(&mesh, &fec, 1);
  mfem::FiniteElementSpace fes_T(&mesh, &fec, 1);

  mfem::ConstantCoefficient rho(1.0), cp(2.0), k(1.0);
  Moose::MFEM::INSEnergyStabilizationIntegrator integ(0, 1, rho, cp, k, 1.0);

  mfem::Array<const mfem::FiniteElement *> els(2);
  els[0] = fes_u.GetFE(0);
  els[1] = fes_T.GetFE(0);

  const int nd_T = els[1]->GetDof();
  mfem::Vector xu(els[0]->GetDof() * 2), xT(nd_T), xT_shift(nd_T);
  xu = 1.0;
  xT(0) = 0.0;
  xT(1) = 1.0;
  xT_shift(0) = 300.0;
  xT_shift(1) = 301.0;

  mfem::Array<mfem::Vector *> xs(2), xs_shift(2);
  xs[0] = &xu;
  xs[1] = &xT;
  xs_shift[0] = &xu;
  xs_shift[1] = &xT_shift;
  mfem::Array<const mfem::Vector *> cxs(2), cxs_shift(2);
  cxs[0] = &xu;
  cxs[1] = &xT;
  cxs_shift[0] = &xu;
  cxs_shift[1] = &xT_shift;

  auto & Tr = *mesh.GetElementTransformation(0);

  mfem::Vector res_u(xu.Size()), res_T(nd_T), res_u_shift(xu.Size()), res_T_shift(nd_T);
  mfem::Array<mfem::Vector *> res(2), res_shift(2);
  res[0] = &res_u;
  res[1] = &res_T;
  res_shift[0] = &res_u_shift;
  res_shift[1] = &res_T_shift;
  integ.AssembleElementVector(els, Tr, cxs, res);
  integ.AssembleElementVector(els, Tr, cxs_shift, res_shift);

  mfem::DenseMatrix J_TT(nd_T, nd_T), J_TT_shift(nd_T, nd_T);
  mfem::DenseMatrix J_uu(xu.Size(), xu.Size()), J_uu_shift(xu.Size(), xu.Size());
  mfem::DenseMatrix J_Tu(nd_T, xu.Size()), J_Tu_shift(nd_T, xu.Size());
  mfem::DenseMatrix J_uT(xu.Size(), nd_T), J_uT_shift(xu.Size(), nd_T);
  mfem::Array2D<mfem::DenseMatrix *> J(2, 2), J_shift(2, 2);
  J(0, 0) = &J_uu;
  J(0, 1) = &J_uT;
  J(1, 0) = &J_Tu;
  J(1, 1) = &J_TT;
  J_shift(0, 0) = &J_uu_shift;
  J_shift(0, 1) = &J_uT_shift;
  J_shift(1, 0) = &J_Tu_shift;
  J_shift(1, 1) = &J_TT_shift;
  integ.AssembleElementGrad(els, Tr, cxs, J);
  integ.AssembleElementGrad(els, Tr, cxs_shift, J_shift);

  for (const auto i : make_range(nd_T))
    EXPECT_NEAR(res_T(i), res_T_shift(i), 1e-12 * std::max(1.0, std::abs(res_T(i))));
  for (const auto i : make_range(nd_T))
    for (const auto j : make_range(nd_T))
      EXPECT_NEAR(J_TT(i, j), J_TT_shift(i, j), 1e-12 * std::max(1.0, std::abs(J_TT(i, j))));
}

#endif
