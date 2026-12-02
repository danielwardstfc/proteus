#ifdef MOOSE_MFEM_ENABLED

#pragma once

#include "EquationSystem.h"

#include <memory>
#include <string>
#include <vector>

// Equation system for the LMMHD app.

// MOOSE adds every kernel in [Kernels] to this object and sorts it by
// (test, trial) variable.

class LmmhdEquationSystem : public Moose::MFEM::EquationSystem
{
public:
  LmmhdEquationSystem() = default;

  /// The kernels MOOSE has sorted into block (test, trial); empty if there are none.
  std::vector<std::shared_ptr<MFEMKernel>> KernelsFor(const std::string & test_var_name,
                                                      const std::string & trial_var_name)
  {
    if (_kernels_map.Has(test_var_name) && _kernels_map.Get(test_var_name)->Has(trial_var_name))
      return _kernels_map.GetRef(test_var_name).GetRef(trial_var_name);
    return {};
  }
};

#endif