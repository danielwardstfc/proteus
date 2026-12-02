//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "LmmhdProblemOperator.h"
#include "MFEMProblem.h"
#include "MFEMKernel.h"
#include "Attributes.h"
#include "LmmhdEquationSystem.h"

#include "BoundaryConditions.hpp"

LmmhdProblemOperator::LmmhdProblemOperator(MFEMProblem & mfem_problem, const lmmhd::Parameters & params)
  : Moose::MFEM::TimeDependentProblemOperator(mfem_problem), _params(params)
{
}

namespace
{
std::string describe(const mfem::ParFiniteElementSpace & f)
{
  return std::string(f.FEColl()->Name()) + ", vdim " + std::to_string(f.GetVDim()) +
         ", ordering " + (f.GetOrdering() == mfem::Ordering::byNODES ? "NODES" : "VDIM");
}

void checkSameSpace(const mfem::ParGridFunction & moose, const mfem::ParGridFunction & lib,
                    const std::string & name)
{
  const auto & mf = *moose.ParFESpace();
  const auto & lf = *lib.ParFESpace();

  const bool same_fec   = std::string(mf.FEColl()->Name()) == lf.FEColl()->Name();
  const bool same_vdim  = mf.GetVDim() == lf.GetVDim();
  // Ordering only changes the layout when there is more than one component.
  const bool same_order = lf.GetVDim() == 1 || mf.GetOrdering() == lf.GetOrdering();
  const bool same_size  = moose.Size() == lib.Size();

  if (!(same_fec && same_vdim && same_order && same_size))
    mooseError("Variable '", name, "' has FE space [", describe(mf), ", size ", moose.Size(),
               "] but the solver needs [", describe(lf), ", size ", lib.Size(), "]");
}

// Replace `list` with the MOOSE kernels for each integrator, if the input file has any.
// Otherwise keep the library's default integrators. Report the choice on rank 0.
void useKernelsIfAny(LmmhdEquationSystem & es, const std::string & test_var, 
                const std::string & trial_var, std::vector<IntegratorGenerator> & list)
{
  const auto kernels = es.KernelsFor(test_var, trial_var);
  std::string source = "MFEM-only integrator";
  if (!kernels.empty())
  {
    list.clear();
    source = "MOOSE kernel(s):";
    for (const auto & kernel : kernels)
    {
      list.push_back([kernel]() { return kernel->createBFIntegrator(); });
      source += " " + kernel->name() + " (" + kernel->type() + ")";
    }
  }
  if (mfem::Mpi::Root())
    mfem::out << "Using " << source << std::endl;
}
} // namespace

void LmmhdProblemOperator::Init(mfem::BlockVector &)
{
  mfem::ParMesh & pmesh = _problem.mesh().getMFEMParMesh();

  if (mfem::Mpi::Root())
    _log_file.open("simulation.log");
  _logger = std::make_unique<Logger>(_log_file);

  _disc = std::make_unique<Discretisation>(pmesh, _params.discretisation);

  mfem::Vector bb_min, bb_max;
  pmesh.GetBoundingBox(bb_min, bb_max);
  // Hard-coded for now: "lid_driven_cavity", "hunt" or "shercliff".
  const std::string case_name = "hunt";

  BoundaryConditions bcs = [&]() {
    if (case_name == "lid_driven_cavity") return LidDrivenCavity(pmesh, bb_max(2));
    if (case_name == "hunt") return Hunt(pmesh, bb_max(1), bb_max(2));
    if (case_name == "shercliff") return Shercliff(pmesh, bb_max(1), bb_max(2));
    mooseError("Unknown case '", case_name, "'");
  }();

  // Initialise integrators.
  auto es = std::dynamic_pointer_cast<LmmhdEquationSystem>(_problem_data.eqn_system);
  if (!es) mooseError("LmmhdProblemOperator needs the LmmhdEquationSystem created by LmmhdProblemComposer");

  FormIntegrators integrators = MFEMOnlyIntegrators(_params);

  // Use MOOSE kernels if found, otherwise the default MFEM integrators.
  useKernelsIfAny(*es, "current_density", "current_density", integrators.Mj);
  useKernelsIfAny(*es, "electric_potential", "current_density", integrators.G);
  useKernelsIfAny(*es, "pressure", "pressure", integrators.smallPressure);

  _stepper = std::make_unique<LmmhdTimeStepper>(_disc->Spaces(), std::move(bcs), _params, integrators, *_logger);

  checkSameSpace(*_problem.getGridFunction("current_density"), _stepper->CurrentDensity(), "current_density");
  checkSameSpace(*_problem.getGridFunction("electric_potential"), _stepper->Potential(), "electric_potential");
  checkSameSpace(*_problem.getGridFunction("velocity"), _stepper->Velocity(), "velocity");
  checkSameSpace(*_problem.getGridFunction("pressure"), _stepper->Pressure(), "pressure");

  // Copy data back to MOOSE variables for first time-step.
  *_problem.getGridFunction("current_density") = _stepper->CurrentDensity();
  *_problem.getGridFunction("electric_potential") = _stepper->Potential();
  *_problem.getGridFunction("velocity") = _stepper->Velocity();
  *_problem.getGridFunction("pressure") = _stepper->Pressure();
}

void LmmhdProblemOperator::Solve()
{
  // The operator builds 1/(theta dt) into its matrices, so MOOSE must use the
  // same, fixed time step.
  const mfem::real_t dt = _problem.dt();
  if (std::abs(dt - _params.time.dt) > 1e-12 * _params.time.dt)
    mooseError("LmmhdProblemOperator: MOOSE time step (", dt,
               ") differs from the composer's dt (", _params.time.dt,
               "). Use a constant dt equal to the composer's.");

  *_logger << "Time step " << _stepper->StepIndex() << ", time = " << _stepper->Time()
           << ", time elapsed = " << mfem::toc() << std::endl;

  const mfem::real_t residual = _stepper->SolveTimeStep();

  // Copy data back to MOOSE variables.
  *_problem.getGridFunction("current_density") = _stepper->CurrentDensity();
  *_problem.getGridFunction("electric_potential") = _stepper->Potential();
  *_problem.getGridFunction("velocity") = _stepper->Velocity();
  *_problem.getGridFunction("pressure") = _stepper->Pressure();

  // Stop simulation if residual is reached (value currently hardcoded).
  if (residual < 1e-5){
    if (mfem::Mpi::Root()) mfem::out << "Residual " << residual << " < " << "1e-5" << ". Simulation terminated." << std::endl;
    _problem.terminateSolve();
  }
}

#endif