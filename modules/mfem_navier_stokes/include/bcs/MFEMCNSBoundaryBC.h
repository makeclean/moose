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

#include "MFEMIntegratedBC.h"
#include "CNSFluxUtils.h"

/**
 * Weak DG boundary condition for compressible Euler and Navier-Stokes supporting:
 * supersonic_inlet, supersonic_outlet, subsonic_inlet, subsonic_outlet,
 * slip_wall, noslip_adiabatic_wall, and noslip_isothermal_wall.
 */
class MFEMCNSBoundaryBC : public MFEMIntegratedBC
{
public:
  static InputParameters validParams();

  MFEMCNSBoundaryBC(const InputParameters & parameters);

  mfem::NonlinearFormIntegrator * createNLIntegrator() override;
  bool isDGBC() const override { return true; }

protected:
  const mfem::real_t _gamma;
  const mfem::real_t _R;
  Moose::MFEM::CNS::RiemannFluxType _flux_type;
  Moose::MFEM::CNS::BoundaryType _bc_type;
  mfem::Vector _U_inf;
  const mfem::real_t _p_out;
  const mfem::real_t _T_wall;
};

#endif
