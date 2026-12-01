//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMSchurComplementPreconditioner.h"
#include "MFEMProblem.h"
#include "libmesh/int_range.h"

registerMooseObject("MooseApp", MFEMSchurComplementPreconditioner);

namespace
{
/// Persistent mfem::Solver adapter so outer Krylov/Newton solvers can call SetOperator() on each
/// Newton iteration without invalidating the preconditioner pointer.
class SchurSolverAdapter : public mfem::Solver
{
public:
  SchurSolverAdapter(MFEMSchurComplementPreconditioner & owner,
                     mfem::Solver *& active_inner,
                     mfem::real_t scale)
    : mfem::Solver(), _owner(owner), _active_inner(active_inner), _scale(scale)
  {
  }

  void SetOperator(const mfem::Operator & op) override
  {
    _owner.UpdateSchurOperator(op);
    if (_active_inner)
    {
      height = _active_inner->Height();
      width = _active_inner->Width();
    }
  }

  void Mult(const mfem::Vector & x, mfem::Vector & y) const override
  {
    mooseAssert(_active_inner, "Schur preconditioner inner solver not initialized.");
    _active_inner->Mult(x, y);
    if (_scale != 1.0)
      y *= _scale;
  }

private:
  MFEMSchurComplementPreconditioner & _owner;
  mfem::Solver *& _active_inner;
  mfem::real_t _scale;
};
} // namespace

InputParameters
MFEMSchurComplementPreconditioner::validParams()
{
  InputParameters params = Moose::MFEM::LinearSolverBase::validParams();
  params.addClassDescription("Schur-complement preconditioner for saddle-point systems "
                             "(e.g., Stokes and Navier-Stokes velocity-pressure blocks).");
  MooseEnum schur_types("mass_matrix diag_schur", "diag_schur");
  params.addParam<MooseEnum>("schur_type",
                             schur_types,
                             "Schur approximation: 'mass_matrix' (pressure mass matrix scaled by "
                             "1/viscosity) or 'diag_schur' (C - B diag(A)^{-1} B^T).");
  params.addParam<unsigned int>(
      "velocity_block", 0, "Block index of the primary (velocity) variable.");
  params.addParam<unsigned int>(
      "pressure_block", 1, "Block index of the saddle-point (pressure) variable.");
  params.addParam<MFEMScalarCoefficientName>(
      "viscosity",
      "Optional viscosity scalar coefficient used to scale the pressure mass matrix.");
  params.addParam<mfem::real_t>(
      "scale", 1.0, "Optional scaling factor applied to the preconditioner action.");
  params.addParam<MFEMSolverName>(
      "inner_solver",
      "Optional MFEM linear solver/preconditioner applied to the approximate Schur matrix. "
      "Defaults to HypreBoomerAMG.");
  return params;
}

MFEMSchurComplementPreconditioner::MFEMSchurComplementPreconditioner(
    const InputParameters & parameters)
  : Moose::MFEM::LinearSolverBase(parameters),
    _schur_type(getParam<MooseEnum>("schur_type") == "mass_matrix" ? SchurType::MASS_MATRIX
                                                                   : SchurType::DIAG_SCHUR),
    _velocity_block(getParam<unsigned int>("velocity_block")),
    _pressure_block(getParam<unsigned int>("pressure_block")),
    _sign(getParam<mfem::real_t>("scale"))
{
  ConstructSolver();
}

void
MFEMSchurComplementPreconditioner::ConstructSolver()
{
  _default_amg = std::make_unique<mfem::HypreBoomerAMG>();
  _default_amg->SetPrintLevel(0);
  _active_inner = _default_amg.get();
  _solver = std::make_unique<SchurSolverAdapter>(*this, _active_inner, _sign);
}

void
MFEMSchurComplementPreconditioner::SetOperatorImpl(const mfem::Operator & op)
{
  _solver->SetOperator(op);
}

void
MFEMSchurComplementPreconditioner::UpdateSchurOperator(const mfem::Operator & /*op*/)
{
  if (!_equation_system)
    mooseError("MFEMSchurComplementPreconditioner requires an EquationSystem context.");

  const auto & blocks = _equation_system->HasJacobianBlocks()
                            ? _equation_system->GetJacobianBlocks()
                            : _equation_system->GetHBlocks();

  const auto nblocks = static_cast<unsigned int>(blocks.NumRows());
  if (_velocity_block >= nblocks || _pressure_block >= nblocks)
    mooseError("MFEMSchurComplementPreconditioner block indices (",
               _velocity_block,
               ", ",
               _pressure_block,
               ") out of range for system with ",
               nblocks,
               " blocks.");

  if (_schur_type == SchurType::MASS_MATRIX)
  {
    auto * p_fespace = _equation_system->GetTestFESpaces().at(_pressure_block);
    mfem::ParBilinearForm mp(p_fespace);
    if (isParamValid("viscosity"))
    {
      auto & mu = getMFEMProblem().getCoefficients().getScalarCoefficient(
          getParam<MFEMScalarCoefficientName>("viscosity"));
      mfem::ConstantCoefficient one(1.0);
      mfem::TransformedCoefficient inv_mu(
          &one, &mu, [](mfem::real_t a, mfem::real_t b) { return a / b; });
      mp.AddDomainIntegrator(new mfem::MassIntegrator(inv_mu));
      mp.Assemble();
      mp.Finalize();
    }
    else
    {
      mp.AddDomainIntegrator(new mfem::MassIntegrator());
      mp.Assemble();
      mp.Finalize();
    }
    _schur_matrix.reset(mp.ParallelAssemble());
  }
  else
  {
    const auto * A = blocks(_velocity_block, _velocity_block);
    const auto * B = blocks(_pressure_block, _velocity_block);
    const auto * Bt = blocks(_velocity_block, _pressure_block);
    const auto * C = blocks(_pressure_block, _pressure_block);

    if (!A || !B || !Bt)
      mooseError("MFEMSchurComplementPreconditioner 'diag_schur' requires non-null A, B, and B^T "
                 "blocks.");

    mfem::Vector diagA;
    A->GetDiag(diagA);
    for (const auto i : make_range(diagA.Size()))
      diagA[i] = (std::abs(diagA[i]) > 1e-14) ? (1.0 / diagA[i]) : 1.0;

    auto Bt_scaled = std::make_unique<mfem::HypreParMatrix>(*Bt);
    Bt_scaled->ScaleRows(diagA);

    std::unique_ptr<mfem::HypreParMatrix> B_Dinv_Bt(mfem::ParMult(B, Bt_scaled.get(), true));

    if (C)
    {
      *B_Dinv_Bt *= -1.0;
      _schur_matrix.reset(mfem::ParAdd(C, B_Dinv_Bt.get()));
    }
    else
      _schur_matrix = std::move(B_Dinv_Bt);
  }

  if (isParamValid("inner_solver"))
  {
    auto & inner = getMFEMProblem().getMFEMObject<Moose::MFEM::LinearSolverBase>(
        "Moose::MFEM::SolverBase", getParam<MFEMSolverName>("inner_solver"));
    _inner_solver = std::static_pointer_cast<Moose::MFEM::LinearSolverBase>(inner.getSharedPtr());
    _active_inner = &_inner_solver->GetSolver();
  }
  else
    _active_inner = _default_amg.get();

  _active_inner->SetOperator(*_schur_matrix);
}

#endif
