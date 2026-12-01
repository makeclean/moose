//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMINSGradPressureKernel.h"
#include "MFEMProblem.h"

registerMooseObject("MFEMNavierStokesApp", MFEMINSGradPressureKernel);

InputParameters
MFEMINSGradPressureKernel::validParams()
{
  InputParameters params = MFEMMixedBilinearFormKernel::validParams();
  params.addClassDescription("Adds the pressure gradient mixed bilinear form integrator to the "
                             "incompressible momentum equation.");
  params.addParam<bool>("integrate_p_by_parts",
                        true,
                        "Whether to integrate the pressure term by parts as -(p, div v).");
  return params;
}

MFEMINSGradPressureKernel::MFEMINSGradPressureKernel(const InputParameters & parameters)
  : MFEMMixedBilinearFormKernel(parameters),
    _integrate_p_by_parts(getParam<bool>("integrate_p_by_parts")),
    _neg_one(-1.0),
    _pos_one(1.0)
{
}

mfem::BilinearFormIntegrator *
MFEMINSGradPressureKernel::createMBFIntegrator()
{
  if (_integrate_p_by_parts)
    return new mfem::TransposeIntegrator(new mfem::VectorDivergenceIntegrator(_neg_one));
  return new mfem::GradientIntegrator(_pos_one);
}

#endif
