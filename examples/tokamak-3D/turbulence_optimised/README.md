# 3D turbulence example with physics-based preconditioning

This is a 3D turbulence run with both electron and ion viscosities enabled,
and all physics-based preconditioners turned on:
```ini
[solver]
cvode_precon_method = user          # Tell CVODE to use Hermes-3 defined precon functions

[braginskii_ion_viscosity]
precondition = true                 # Enable preconditioner for parallel ion viscosity

[braginskii_electron_viscosity]
precondition = true                 # Enable preconditioner for parallel electron viscosity

[vorticity]
precondition_n0 = true              # Enable preconditioner for the n=0 part of the vorticity + parallel electron momentum block
precondition_n0_reuse_steps = 10    # Adjust the number of internal solver steps for which the vorticity preconditioner is reused

[e]
precondition = true                 # Enable preconditioner for parallel electron thermal condution

[i]
precondition = true                 # Enable preconditioner for parallel ion thermal condution
```
Some small smoothing of the Bohm boundary condition is also used to improve
performance of the viscosity preconditioners:

```ini
[sheath_boundary]
bohm_smoothing = 0.005              # Increases sheath fluxes by at most 0.25%
```

Preconditioning (particularly of the viscosities and vorticity) will provides 
significant speedup through reducing the number of RHS iterations and/or increasing 
the size of the timestep taken by CVODE. The performance improvements will typically 
be more apparent on larger grids, especially those with high poloidal resolution, 
and as the initial electric field transient relaxes and turbulent fluctuations develop.

To aid with initialising the simulation, anomalous diffusion is enabled for
both species:

```ini
[e]
type = ..., anomalous_diffusion
anomalous_D = 1.0
anomalous_chi = 2.5
anomalous_nu = 0.2

[i]
type = ..., anomalous_diffusion
anomalous_D = 1.0
anomalous_chi = 2.5
anomalous_nu = 0.2
```

This prevents a buildup of particles and heat in the core
before turbulence has got going, which can trigger huge transients which
cause the simulation to crash. After turbulence has developed the anomalous
diffusivities can be ramped down or turned off entirely.

Note that the vorticity preconditioner will solve the reduced shear-Alfven 
wave system using BOUT++'s CoupledXY solver interface to PETSc. By default, 
it will use gmres with ilu preconditioning. Some other options are provided 
in the input file, outlined in the section `[vorticity:n0_solver:petsc]`. 
Using PETSc's telescope preconditioner has been found to generally work 
quite well. 
