//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMBlockLowerTriangularPreconditioner.h"
#include "MFEMSchurComplementPreconditioner.h"
#include "MFEMProblem.h"
#include "libmesh/int_range.h"

registerMooseObject("MooseApp", MFEMBlockLowerTriangularPreconditioner);

namespace
{
class BlockLowerTriAdapter : public mfem::Solver
{
public:
  BlockLowerTriAdapter(MFEMBlockLowerTriangularPreconditioner & owner,
                       std::unique_ptr<mfem::BlockLowerTriangularPreconditioner> & bprec)
    : mfem::Solver(), _owner(owner), _bprec(bprec)
  {
  }

  void SetOperator(const mfem::Operator & op) override
  {
    _owner.UpdateBlockOperator(op);
    if (_bprec)
    {
      height = _bprec->Height();
      width = _bprec->Width();
    }
  }

  void Mult(const mfem::Vector & x, mfem::Vector & y) const override
  {
    mooseAssert(_bprec, "BlockLowerTriangularPreconditioner not initialized.");
    _bprec->Mult(x, y);
  }

private:
  MFEMBlockLowerTriangularPreconditioner & _owner;
  std::unique_ptr<mfem::BlockLowerTriangularPreconditioner> & _bprec;
};
} // namespace

InputParameters
MFEMBlockLowerTriangularPreconditioner::validParams()
{
  InputParameters params = Moose::MFEM::LinearSolverBase::validParams();
  params.addClassDescription("Block lower-triangular preconditioner wrapping "
                             "mfem::BlockLowerTriangularPreconditioner for multi-variable MFEM "
                             "systems (e.g., saddle-point Stokes/Navier-Stokes).");
  params.addRequiredParam<std::vector<MFEMSolverName>>(
      "blocks", "List of MFEM solver/preconditioner names, one per variable block.");
  params.addParam<std::vector<VariableName>>(
      "variables",
      {},
      "Optional variable names corresponding to 'blocks' (order-independent mapping).");
  return params;
}

MFEMBlockLowerTriangularPreconditioner::MFEMBlockLowerTriangularPreconditioner(
    const InputParameters & parameters)
  : Moose::MFEM::LinearSolverBase(parameters),
    _block_solver_names(getParam<std::vector<MFEMSolverName>>("blocks")),
    _variable_names(getParam<std::vector<VariableName>>("variables"))
{
  ConstructSolver();
}

void
MFEMBlockLowerTriangularPreconditioner::ConstructSolver()
{
  _solver = std::make_unique<BlockLowerTriAdapter>(*this, _bprec);
}

void
MFEMBlockLowerTriangularPreconditioner::SetOperatorImpl(const mfem::Operator & op)
{
  _solver->SetOperator(op);
}

void
MFEMBlockLowerTriangularPreconditioner::UpdateBlockOperator(const mfem::Operator & op)
{
  if (!_equation_system)
    mooseError("MFEMBlockLowerTriangularPreconditioner requires an EquationSystem context.");

  const auto & eq_offsets = _equation_system->GetBlockOffsets();
  const auto nblocks = static_cast<unsigned int>(eq_offsets.Size() - 1);
  if (_block_solver_names.size() != nblocks)
    paramError("blocks",
               "Expected ",
               nblocks,
               " block solvers matching the equation system variables, but got ",
               _block_solver_names.size(),
               ".");

  const auto & blocks = _equation_system->HasJacobianBlocks()
                            ? _equation_system->GetJacobianBlocks()
                            : _equation_system->GetHBlocks();

  _offsets = eq_offsets;
  _bprec = std::make_unique<mfem::BlockLowerTriangularPreconditioner>(_offsets);

  const auto & trial_vars = _equation_system->GetTrialVarNames();
  _block_solvers.resize(nblocks);
  for (const auto i : make_range(nblocks))
  {
    unsigned int solver_idx = i;
    if (!_variable_names.empty())
    {
      auto it = std::find(_variable_names.begin(), _variable_names.end(), trial_vars.at(i));
      if (it == _variable_names.end())
        paramError("variables",
                   "Variable '",
                   trial_vars.at(i),
                   "' from EquationSystem not listed in 'variables'.");
      solver_idx = static_cast<unsigned int>(std::distance(_variable_names.begin(), it));
    }

    auto & child = getMFEMProblem().getMFEMObject<Moose::MFEM::LinearSolverBase>(
        "Moose::MFEM::SolverBase", _block_solver_names[solver_idx]);
    _block_solvers[i] =
        std::static_pointer_cast<Moose::MFEM::LinearSolverBase>(child.getSharedPtr());

    if (dynamic_cast<MFEMSchurComplementPreconditioner *>(&child))
      child.SetOperator(op);
    else if (blocks(i, i))
      child.SetOperator(*blocks(i, i));
    else
      mooseError("MFEMBlockLowerTriangularPreconditioner: diagonal block (",
                 i,
                 ", ",
                 i,
                 ") is null and its solver is not a Schur-complement preconditioner.");

    _bprec->SetDiagonalBlock(i, &child.GetSolver());

    for (const auto j : make_range(i))
      if (blocks(i, j))
        _bprec->SetBlock(i, j, const_cast<mfem::HypreParMatrix *>(blocks(i, j)));
  }
}

#endif
