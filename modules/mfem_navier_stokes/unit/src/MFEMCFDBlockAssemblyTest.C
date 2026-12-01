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
#include "libmesh/ignore_warnings.h"
#include "mfem.hpp"
#include "libmesh/restore_warnings.h"
#include "INSTractionViscousIntegrator.h"
#include "INSCoupledIntegrators.h"
#include "libmesh/int_range.h"
#include <cmath>

using libMesh::make_range;

TEST(MFEMCFDBlockAssemblyTest, StokesTaylorHoodBlockLowerTriangularSolve)
{
  mfem::Hypre::Init();
  mfem::Mesh serial_mesh = mfem::Mesh::MakeCartesian2D(4, 4, mfem::Element::QUADRILATERAL);
  mfem::ParMesh pmesh(MPI_COMM_WORLD, serial_mesh);

  mfem::H1_FECollection fec_u(2, 2);
  mfem::H1_FECollection fec_p(1, 2);
  mfem::ParFiniteElementSpace fes_u(&pmesh, &fec_u, 2);
  mfem::ParFiniteElementSpace fes_p(&pmesh, &fec_p, 1);

  mfem::Array<int> offsets(3);
  offsets[0] = 0;
  offsets[1] = fes_u.TrueVSize();
  offsets[2] = fes_p.TrueVSize();
  offsets.PartialSum();

  mfem::ConstantCoefficient mu(1.0);
  mfem::ConstantCoefficient neg_one(-1.0);

  mfem::ParBilinearForm a(&fes_u);
  a.AddDomainIntegrator(new mfem::VectorDiffusionIntegrator(mu));
  a.Assemble();
  a.Finalize();

  mfem::ParMixedBilinearForm b(&fes_u, &fes_p);
  b.AddDomainIntegrator(new mfem::VectorDivergenceIntegrator(neg_one));
  b.Assemble();
  b.Finalize();

  // Impose lid-driven cavity Dirichlet BC on all boundaries (top = (1, 0), others = (0, 0))
  mfem::Array<int> ess_bdr(pmesh.bdr_attributes.Max());
  ess_bdr = 1;
  mfem::Array<int> ess_tdof_u, ess_tdof_p;
  fes_u.GetEssentialTrueDofs(ess_bdr, ess_tdof_u);
  // Pin single pressure DoF 0 on rank 0
  int myid = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &myid);
  if (myid == 0 && fes_p.TrueVSize() > 0)
    ess_tdof_p.Append(0);

  mfem::ParGridFunction u_gf(&fes_u), p_gf(&fes_p);
  u_gf = 0.0;
  p_gf = 0.0;
  mfem::Vector top_vel(2);
  top_vel(0) = 1.0;
  top_vel(1) = 0.0;
  mfem::VectorConstantCoefficient top_coef(top_vel);
  mfem::Array<int> top_bdr(pmesh.bdr_attributes.Max());
  top_bdr = 0;
  if (top_bdr.Size() >= 3)
    top_bdr[2] = 1; // top boundary attribute in MakeCartesian2D
  u_gf.ProjectBdrCoefficient(top_coef, top_bdr);

  mfem::ParLinearForm f(&fes_u), g(&fes_p);
  f = 0.0;
  g = 0.0;

  mfem::HypreParMatrix A, B;
  mfem::Vector xu, rhs_u, xp, rhs_p;
  a.FormLinearSystem(ess_tdof_u, u_gf, f, A, xu, rhs_u);
  b.FormRectangularLinearSystem(ess_tdof_u, ess_tdof_p, u_gf, g, B, xp, rhs_p);
  std::unique_ptr<mfem::HypreParMatrix> Bt(B.Transpose());

  // Pressure mass matrix for Schur preconditioner
  mfem::ParBilinearForm mp(&fes_p);
  mp.AddDomainIntegrator(new mfem::MassIntegrator());
  mp.Assemble();
  mp.Finalize();
  std::unique_ptr<mfem::HypreParMatrix> Mp(mp.ParallelAssemble());

  mfem::BlockOperator S(offsets);
  S.SetBlock(0, 0, &A);
  S.SetBlock(0, 1, Bt.get());
  S.SetBlock(1, 0, &B);

  mfem::HypreBoomerAMG amg_u(A);
  amg_u.SetPrintLevel(0);
  mfem::HypreBoomerAMG amg_p(*Mp);
  amg_p.SetPrintLevel(0);

  mfem::BlockDiagonalPreconditioner prec(offsets);
  prec.SetDiagonalBlock(0, &amg_u);
  prec.SetDiagonalBlock(1, &amg_p);

  mfem::BlockVector sol(offsets), rhs(offsets);
  sol = 0.0;
  rhs.GetBlock(0) = rhs_u;
  rhs.GetBlock(1) = rhs_p;

  mfem::FGMRESSolver fgmres(MPI_COMM_WORLD);
  fgmres.SetRelTol(1e-10);
  fgmres.SetMaxIter(200);
  fgmres.SetKDim(50);
  fgmres.SetPrintLevel(0);
  fgmres.SetOperator(S);
  fgmres.SetPreconditioner(prec);
  fgmres.Mult(rhs, sol);

  EXPECT_TRUE(fgmres.GetConverged());
  EXPECT_LT(fgmres.GetFinalNorm() / std::max(fgmres.GetInitialNorm(), 1e-14), 1e-8);
}

#endif
