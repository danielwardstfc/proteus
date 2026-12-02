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

#pragma once

#include "MFEMMixedBilinearFormKernel.h"

/**
 * \f[
 * (k \vec\nabla \cdot \vec u, v)
 * \f]
 */
class LmmhdMixedScalarDivergenceKernel : public MFEMMixedBilinearFormKernel
{
public:
  static InputParameters validParams();

  LmmhdMixedScalarDivergenceKernel(const InputParameters & parameters);

  virtual mfem::BilinearFormIntegrator * createMBFIntegrator() override;

protected:
  mfem::Coefficient & _coef;
};

#endif