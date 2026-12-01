//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMCNSInitialCondition.h"
#include "MFEMProblem.h"
#include "libmesh/int_range.h"

registerMooseObject("MFEMNavierStokesApp", MFEMCNSInitialCondition);

InputParameters
MFEMCNSInitialCondition::validParams()
{
  InputParameters params = MFEMInitialCondition::validParams();
  params.addClassDescription("Projects a uniform conservative state vector "
                             "U = (rho, rho*u..., rho*E) onto an MFEM DG variable.");
  params.addRequiredParam<std::vector<mfem::real_t>>(
      "state", "Initial conservative state vector of length dim + 2.");
  return params;
}

MFEMCNSInitialCondition::MFEMCNSInitialCondition(const InputParameters & parameters)
  : MFEMInitialCondition(parameters)
{
  const auto & s = getParam<std::vector<mfem::real_t>>("state");
  _state.SetSize(s.size());
  for (const auto i : index_range(s))
    _state(i) = s[i];
}

void
MFEMCNSInitialCondition::execute()
{
  auto grid_function = getMFEMProblem().getGridFunction(getParam<VariableName>("variable"));
  mfem::VectorConstantCoefficient coef(_state);
  grid_function->ProjectCoefficient(coef);
}

#endif
