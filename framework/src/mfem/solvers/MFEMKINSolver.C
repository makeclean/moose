//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#if defined(MOOSE_MFEM_ENABLED) && defined(MFEM_USE_SUNDIALS)

#include "MFEMKINSolver.h"
#include "MFEMProblem.h"

registerMooseObject("MooseApp", MFEMKINSolver);

InputParameters
MFEMKINSolver::validParams()
{
  InputParameters params = Moose::MFEM::NonlinearSolverBase::validParams();
  params.addClassDescription(
      "Wrapper for mfem::KINSolver (SUNDIALS KINSOL) supporting Newton, line search, Picard, "
      "and Anderson-accelerated fixed-point nonlinear solves.");
  MooseEnum strategies("none linesearch picard fp", "linesearch");
  params.addParam<MooseEnum>("strategy", strategies, "KINSOL globalization strategy.");
  params.addParam<int>("maa", 0, "Anderson acceleration subspace size (for picard/fp).");
  params.addParam<mfem::real_t>("rel_tol", 1e-8, "Relative nonlinear residual tolerance.");
  params.addParam<mfem::real_t>("abs_tol", 1e-10, "Absolute nonlinear residual tolerance.");
  params.addParam<int>("max_its", 50, "Maximum number of nonlinear iterations.");
  params.addParam<int>("print_level", 1, "KINSOL print verbosity level (0-3).");
  return params;
}

MFEMKINSolver::MFEMKINSolver(const InputParameters & parameters)
  : Moose::MFEM::NonlinearSolverBase(parameters)
{
  const std::string strat = getParam<MooseEnum>("strategy");
  _requires_gradient = (strat == "none" || strat == "linesearch");
  ConstructSolver();
}

void
MFEMKINSolver::ConstructSolver()
{
  const std::string strat = getParam<MooseEnum>("strategy");
  int kin_strategy = KIN_LINESEARCH;
  if (strat == "none")
    kin_strategy = KIN_NONE;
  else if (strat == "picard")
    kin_strategy = KIN_PICARD;
  else if (strat == "fp")
    kin_strategy = KIN_FP;

  auto solver = std::make_unique<mfem::KINSolver>(getMFEMProblem().getComm(), kin_strategy, true);
  solver->SetRelTol(getParam<mfem::real_t>("rel_tol"));
  solver->SetAbsTol(getParam<mfem::real_t>("abs_tol"));
  solver->SetMaxIter(getParam<int>("max_its"));
  solver->SetPrintLevel(getParam<int>("print_level"));
  if (const int maa = getParam<int>("maa"); maa > 0)
    solver->SetMAA(maa);

  _solver = std::move(solver);
}

void
MFEMKINSolver::SetLinearSolver(mfem::Solver & solver)
{
  cast_ref<mfem::KINSolver &>(GetSolver()).SetSolver(solver);
}

#endif
