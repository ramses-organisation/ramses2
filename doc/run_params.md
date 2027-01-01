## Run parameters

This block, called `&RUN_PARAMS`, contains the run global control
parameters.

| Variable name, syntax, default value | Fortran type  | Description               |
|:---------------------------- |:------------- |:------------------------- |
| `cosmo=.false.`              |  `logical`    | Activate cosmological supercomoving cooordinates and computes the expansion factor |
| `pic=.false.`                |  `logical`    | Activate Particle-In-Cell solver |
| `poisson=.false.`            |  `logical`    | Activate Poisson solver for self-gravity |
| `hydro=.false.`              |  `logical`    | Activate hydro or MHD solver. |
| `rt=.false.`                 |  `logical`    | Activate radiative transfer solver. |
| `cr=.false.`                 |  `logical`    | Activate cosmic rays solver. |
| `clump_only=.false.`         |  `logical`    | Run only the clump finder on the initial conditions and stops the simulation |
| `verbose=.false.`            |  `logical`    | Activate verbose mode |
| `debug=.false.`              |  `logical`    | Activate debug mode |
| `static_mesh=.false.`        |  `logical`    | Activate static mesh refinement |
| `static_gas=.false.`         |  `logical`    | Turn off hydro variables update |
| `nrestart=0`                 |  `integer`    | Backup file number from which the code loads checkpoint/restart data and resumes the simulation, The default value, zero, is for a fresh start from the beginning (time=0).   |
| `nstepmax=1000000`           |  `integer`    | Maximum number of coarse time step. This can be used to terminate the simulation after a fixed amount of main steps. |
| `ncontrol=1`                 |  `integer`    | Frequency of screen output for control lines (to stdout), usually redirected into a log file, in units of fine time steps. A fine step line is printed every `ncontrol` fine steps, and the coarse step summary (mesh structure, conservation) at the end of the next coarse step. |
| `nremap=10`                  |  `integer`    | Frequency of call, in units of coarse time steps, for the particle load balancing routine, for MPI runs only. The default value of 10 means every 10 coarse step. Particles are also balanced once at startup, even with `nremap=0`. Not used if `load_balance=.false.`. |
| `load_balance=.true.`        |  `logical`    | Load balance the octs of each level independently every time the grid is refined, for MPI runs only. If `.false.`, the domain decomposition is set at `levelmin` and every finer oct stays on the rank of its `levelmin` ancestor. Each rank then reads its own file at restart, so the backup must be written with `load_balance=.false.` and the same number of ranks. Particles are then sent after each drift to the rank that owns their position, so `npartmax` must fit the fullest rank. On GPU, the default is `.false.`, and it is required on several ranks. |
| `da_over_a_max=0.1`          |  `real`       | Maximum relative change of the expansion factor, `da/a`, allowed in one time step (cosmological runs only). Lower it, e.g. to 0.01, to resolve the early thermal history when no other condition limits the time step. |
| `mpi_device_buffers=.true.`  |  `logical`    | Pass device halo buffers directly to MPI on multiple GPUs. This requires CUDA-aware MPI. Set to `.false.` to use pinned host buffers (not available with particles). |
| `nsubcycle=2,2,2,2,2,2,`     |  `integer array`    | Number of fine level sub-cycling steps within one coarser level time step. Each value in the array corresponds to a given level of refinement, starting from the coarse grid at `levelmin` up to the finest level at `levelmax`. `nsubcycle(1)=1` means that `levelmin` and `levelmin+1` are synchronized. To enforce single time stepping across the whole AMR hierarchy, you need to set `nsubcycle=1,1,1,1,1,1,1,`|
