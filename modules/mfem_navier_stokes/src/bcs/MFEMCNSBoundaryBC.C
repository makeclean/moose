//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMCNSBoundaryBC.h"
#include "CNSIntegrators.h"
#include "MFEMProblem.h"
#include "libmesh/int_range.h"

registerMooseObject("MFEMNavierStokesApp", MFEMCNSBoundaryBC);

InputParameters
MFEMCNSBoundaryBC::validParams()
{
  InputParameters params = MFEMIntegratedBC::validParams();
  params.addClassDescription("Weak DG boundary-face Riemann flux condition for compressible "
                             "Euler and Navier-Stokes.");
  params.addParam<mfem::real_t>("gamma", 1.4, "Ratio of specific heats.");
  params.addParam<mfem::real_t>("R", 287.05, "Specific gas constant.");
  MooseEnum fluxes("rusanov hllc roe", "rusanov");
  params.addParam<MooseEnum>("flux", fluxes, "Numerical Riemann flux scheme.");
  MooseEnum bc_types("supersonic_inlet supersonic_outlet subsonic_inlet subsonic_outlet "
                     "slip_wall noslip_adiabatic_wall noslip_isothermal_wall",
                     "slip_wall");
  params.addRequiredParam<MooseEnum>("bc_type", bc_types, "Compressible boundary condition type.");
  params.addParam<std::vector<mfem::real_t>>(
      "farfield_state",
      {},
      "Conservative farfield/inlet state vector (rho, rho*u..., rho*E) for inlet BCs.");
  params.addParam<mfem::real_t>("p_out", 101325.0, "Back pressure for subsonic_outlet.");
  params.addParam<mfem::real_t>("T_wall", 300.0, "Wall temperature for noslip_isothermal_wall.");
  return params;
}

MFEMCNSBoundaryBC::MFEMCNSBoundaryBC(const InputParameters & parameters)
  : MFEMIntegratedBC(parameters),
    _gamma(getParam<mfem::real_t>("gamma")),
    _R(getParam<mfem::real_t>("R")),
    _p_out(getParam<mfem::real_t>("p_out")),
    _T_wall(getParam<mfem::real_t>("T_wall"))
{
  const std::string f = getParam<MooseEnum>("flux");
  if (f == "hllc")
    _flux_type = Moose::MFEM::CNS::RiemannFluxType::HLLC;
  else if (f == "roe")
    _flux_type = Moose::MFEM::CNS::RiemannFluxType::ROE;
  else
    _flux_type = Moose::MFEM::CNS::RiemannFluxType::RUSANOV;

  const std::string b = getParam<MooseEnum>("bc_type");
  if (b == "supersonic_inlet")
    _bc_type = Moose::MFEM::CNS::BoundaryType::SUPERSONIC_INLET;
  else if (b == "supersonic_outlet")
    _bc_type = Moose::MFEM::CNS::BoundaryType::SUPERSONIC_OUTLET;
  else if (b == "subsonic_inlet")
    _bc_type = Moose::MFEM::CNS::BoundaryType::SUBSONIC_INLET;
  else if (b == "subsonic_outlet")
    _bc_type = Moose::MFEM::CNS::BoundaryType::SUBSONIC_OUTLET;
  else if (b == "noslip_adiabatic_wall")
    _bc_type = Moose::MFEM::CNS::BoundaryType::NOSLIP_ADIABATIC_WALL;
  else if (b == "noslip_isothermal_wall")
    _bc_type = Moose::MFEM::CNS::BoundaryType::NOSLIP_ISOTHERMAL_WALL;
  else
    _bc_type = Moose::MFEM::CNS::BoundaryType::SLIP_WALL;

  const auto & state_vec = getParam<std::vector<mfem::real_t>>("farfield_state");
  _U_inf.SetSize(state_vec.size());
  for (const auto i : index_range(state_vec))
    _U_inf(i) = state_vec[i];
}

mfem::NonlinearFormIntegrator *
MFEMCNSBoundaryBC::createNLIntegrator()
{
  return new Moose::MFEM::CNS::CNSBoundaryFaceIntegrator(
      _gamma, _R, _flux_type, _bc_type, _U_inf, _p_out, _T_wall);
}

#endif
