//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

// App copy of MFEMMixedScalarDivergenceKernel from MOOSE PR #33885 (idaholab/moose),
// part of the MOOSE framework, LGPL 2.1. Delete this copy once the PR is merged and
// switch the input file to type = MFEMMixedScalarDivergenceKernel.

#ifdef MOOSE_MFEM_ENABLED

#include "LmmhdMixedScalarDivergenceKernel.h"

registerMooseObject("LmmhdMooseApp", LmmhdMixedScalarDivergenceKernel);

InputParameters
LmmhdMixedScalarDivergenceKernel::validParams()
{
  InputParameters params = MFEMMixedBilinearFormKernel::validParams();
  params.addClassDescription("Adds the domain integrator to an MFEM problem for the mixed bilinear "
                             "form $(k \\vec\\nabla \\cdot \\vec u, v)_\\Omega$ arising from the "
                             "weak form of the operator $k \\vec\\nabla \\cdot \\vec u$.");
  params.addParam<MFEMScalarCoefficientName>("coefficient", "1.", "Name of property k to use.");
  return params;
}

LmmhdMixedScalarDivergenceKernel::LmmhdMixedScalarDivergenceKernel(const InputParameters & parameters)
  : MFEMMixedBilinearFormKernel(parameters), _coef(getScalarCoefficient("coefficient"))
{
}

mfem::BilinearFormIntegrator *
LmmhdMixedScalarDivergenceKernel::createMBFIntegrator()
{
  return new mfem::MixedScalarDivergenceIntegrator(_coef);
}

#endif