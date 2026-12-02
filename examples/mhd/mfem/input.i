[Mesh]
  type = MFEMFileMesh            # file-based MFEM mesh
  file = box_clustered.mesh
[]

[Problem]
  type = MFEMProblem
[]

[ProblemComposers]
  [lmmhd]
    type = LmmhdProblemComposer
    dt = 0.01
    Re = 10.0
    kappa = 2.5
    B = '0 0 1'
  []
[]

[FESpaces]
  [RT0]
    type = MFEMGenericFESpace
    fec_name = RT_3D_P0
  []
  [L2_0]
    type = MFEMGenericFESpace
    fec_name = L2_3D_P0
  []
  [H1_2_vec]
    type = MFEMGenericFESpace
    fec_name = H1_3D_P2
    vdim = 3
    ordering = NODES
  []
  [H1_1]
    type = MFEMGenericFESpace
    fec_name = H1_3D_P1
  []
[]

[AuxVariables]
  [current_density]
    type = MFEMVariable
    fespace = RT0
  []
  [electric_potential]
    type = MFEMVariable
    fespace = L2_0
  []
  [velocity]
    type = MFEMVariable
    fespace = H1_2_vec
  []
  [pressure]
    type = MFEMVariable
    fespace = H1_1
  []
[]

[Kernels]
  [mj]
    type = MFEMVectorFEMassKernel
    variable = current_density
    coefficient = 1.0
  []
  [g]
    type = MFEMVectorFEDivergenceKernel
    variable = electric_potential
    trial_variable = current_density
    coefficient = -1.0
  []
  [smallPressure]
    type = MFEMMassKernel
    variable = pressure
    coefficient = 1.0e-12
  []
[]

[Executioner]
  type = MFEMTransient
  dt = 0.01                  # must equal the composers dt
  end_time = 20
  device = cpu
[]

[Outputs]
  [ParaView]
    type = MFEMParaViewDataCollection
    file_base = OutputData/lmmhd
    time_step_interval = 5
    execute_on = 'INITIAL TIMESTEP_END FINAL'
  []
[]
