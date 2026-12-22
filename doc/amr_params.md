This sets of parameters, contained in the namelist block `&AMR_PARAMS`, controls the AMR grid global properties. Parameters specifying the refinement strategy are described in the namelist block `&REFINE_PARAMS` and are used only if `levelmax>levelmin`.

| Variable name, syntax, default value | Fortran type  | Description       |
|:---------------------------- |:------------- |:------------------------- |
| `levelmin=1`                 |  `integer`    | Minimum level of refinement. This parameter sets the size of the coarse (or base) grid to `nx=2**levelmin`.|
| `levelmax=1`                 |  `integer`    | Maximum level of refinement. If `levelmax=levelmin`, the simulation will be executed on a standad Cartesian grid of linear size `nx=2**levelmin`|
| `ngridmax=0`                 |  `integer`    | Maximum number of grids (or octs) that can be allocated during the run within each MPI process. `ngridmax+ncachemax` must not exceed 2^29 = 536,870,912 per MPI rank. |
| `npartmax=0`                 |  `integer`    | Maximum number of dark matter particles that can be allocated during the run within each MPI process. |
| `ncachemax=0`                |  `integer`    | Maximum number of cache lines per MPI rank allocated for the software cache (at least 10000 are allocated). On the CUDA GPU it also holds the ghost octs made at refinement boundaries. Setting `ncachemax=0` disables interpolated ghost octs on a single CUDA rank, which suits AMR N-body runs and uniform grids. Single-rank CUDA AMR runs with hydro, MHD, RT or CR need ghost octs and must set `ncachemax>0`; they stop at startup otherwise. Multi-rank CUDA runs use this cache for the full resident halo and the ghost octs even at the default setting, and stop with a message if it is too small. |
| `nhalomax=0`                |  `integer`    | Maximum number of remote keys per MPI rank shared by CPU gravity and the Godunov step across all AMR levels, including absent octs. Zero disables the AMR halo. Unstored neighbours use the ordinary cache, sized independently by `ncachemax`. Cache synchronisation is skipped only on levels covered on all ranks. With `debug=.true.` in `&RUN_PARAMS`, the halo keys and slots are checked after each rebuild. CUDA and Metal require zero. |
| `nexpand=1`                  |  `integer`    | Number of times the mesh expansion is applied to the refinement map (see mesh smoothing).|
| `boxlen=1.0`                 |  `real`       | Logical box size in code units. It corresponds to the square box in which Cartesian indices as well as Hilbert indices are defined.|

### CPU halo

The Godunov step uses the halo on multiple MPI ranks for moving gas in a fully periodic box with `nbound=0`, without MHD or `TRCFLX`. Gravity gets the face neighbours first. Hydro reuses them and takes the remaining slots for other neighbours and parents. When both are active, rebuilding the AMR lists can shift the Hydro slots, so we rebuild the Hydro lists from `levelmin`.

With the Hydro halo enabled, each rank reserves `nhalomax` extra octs in both `uold` and `unew`, even if gravity uses all the slots. The hash table, export lists and exchange buffers also need memory. Several ranks can request the same oct. The temporary multigrid mesh has its own [`nhalomax_mg`](poisson_params.md).
