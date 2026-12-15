# Namelists

Parameter files for the RAMSES test cases. Each namelist starts with a short
header that gives the exact `make` command needed to build the matching
executable. The tables below repeat that build line (run it in `bin/`), so you
can pick a test without opening the file. Run from the repository root:

```bash
bin/ramses<N>d namelist/<file>.nml
```

The six canonical tests from the top-level `README.md` are marked with ★.

Each namelist appears in one primary section only. The quick-reference
lists at the end cut across the sections.

## 1. Hydrodynamics (`HYDRO=1`)

| Namelist | Dim | Description | Build |
|---|---|---|---|
| `tube1d.nml` ★ | 1D | Sod shock tube | `NDIM=1 HYDRO=1` |
| `sedov1d.nml` | 1D | Sedov blast wave | `NDIM=1 HYDRO=1` |
| `blast1d.nml` | 1D | Interacting blast waves | `NDIM=1 HYDRO=1` |
| `advect1d.nml` | 1D | Simple advection test | `NDIM=1 HYDRO=1` |
| `isothermal_shock.nml` | 1D | Colliding isothermal flows (Mach 10), exact solution in header | `NDIM=1 HYDRO=1` |
| `sedov2d.nml` ★ | 2D | Sedov blast wave | `NDIM=2 MPI=1 HYDRO=1` |
| `double_mach.nml` | 2D | Double Mach reflection | `NDIM=2 MPI=1 HYDRO=1 INIT=DOUBLEMACH` |
| `rayleigh_taylor.nml` | 2D | Rayleigh–Taylor instability | `NDIM=2 MPI=1 HYDRO=1 INIT=INSTA` |
| `sedov3d.nml` ★ | 3D | Sedov blast wave, uniform grid | `NDIM=3 MPI=1 HYDRO=1 NSUBGRID=4` |
| `sedov3d_amr.nml` | 3D | Sedov blast wave with AMR (CPU or GPU) | `NDIM=3 MPI=1 HYDRO=1 NSUBGRID=4` / `NDIM=3 COMPILER=NVHPC HYDRO=1` |
| `turb3d.nml` | 3D | Driven turbulence (needs FFTW) | `NDIM=3 MPI=1 HYDRO=1 TURB=1` |

## 2. Magnetohydrodynamics (`MHD=1`)

| Namelist | Dim | Description | Build |
|---|---|---|---|
| `brio_wu.nml` | 1D | Brio & Wu (1988) shock tube | `NDIM=1 HYDRO=1 MHD=1` |
| `dai_woodward.nml` | 1D | Dai & Woodward (1998) shock tube | `NDIM=1 HYDRO=1 MHD=1` |
| `alfven_wave.nml` | 1D | Alfvén wave propagation | `NDIM=1 HYDRO=1 MHD=1 INIT=ALFVENWAVE` |
| `loop.nml` ★ | 2D | Field loop advection | `NDIM=2 MPI=1 HYDRO=1 MHD=1 INIT=LOOP` |
| `ot.nml` | 2D | Orszag–Tang vortex | `NDIM=2 MPI=1 HYDRO=1 MHD=1 INIT=OT` |
| `current_sheet.nml` | 2D | Current sheet (Gardiner & Stone 2005) | `NDIM=2 MPI=1 HYDRO=1 MHD=1 INIT=CURRENTSHEET` |
| `cpaw.nml` | 3D | Circularly polarized Alfvén wave (exact nonlinear solution) | `NDIM=3 HYDRO=1 MHD=1 INIT=CPAW` |
| `abc.nml` | 3D | ABC flow dynamo (Teyssier, Fromang & Dormy 2006) | `NDIM=3 MPI=1 HYDRO=1 MHD=1 INIT=ABC NSUBGRID=4` |
| `pono.nml` | 3D | Ponomarenko dynamo (Teyssier, Fromang & Dormy 2006) | `NDIM=3 MPI=1 HYDRO=1 MHD=1 INIT=PONO` |
| `beltrami.nml` | 3D | Beltrami field decay, Ohmic + ambipolar diffusion | `NDIM=3 HYDRO=1 MHD=1 INIT=BELTRAMI` |
| `beltrami_amr.nml` | 3D | Same, with one level of refinement | `NDIM=3 HYDRO=1 MHD=1 INIT=BELTRAMI` |
| `ot_gpu.nml` | 3D | Orszag–Tang on a uniform 32³ grid, GPU | `NDIM=3 HYDRO=1 MHD=1 INIT=OT COMPILER=NVHPC NSUBGRID=2 NPRE=4 FASTMATH=1` |
| `turb_mhd.nml` | 3D | Driven MHD turbulence (needs FFTW) | `NDIM=3 MPI=1 HYDRO=1 TURB=1 MHD=1` |

## 3. Self-gravitating gas: collapse and sinks (`GRAV=1`)

| Namelist | Dim | Description | Build |
|---|---|---|---|
| `coeur.nml` ★ | 3D | Molecular cloud core collapse | `NDIM=3 MPI=1 GRAV=1 HYDRO=1 UNITS=COEUR INIT=COEUR` |
| `boss_bodenheimer.nml` | 3D | Boss & Bodenheimer (1979) collapse | `NDIM=3 MPI=1 GRAV=1 HYDRO=1 MHD=1 INIT=COLLAPSE` |
| `boss_bodenheimer_sink.nml` | 3D | Same, with sink formation and Bondi accretion | `NDIM=3 MPI=1 GRAV=1 HYDRO=1 MHD=1 INIT=COLLAPSE` |
| `bondi.nml` | 3D | Bondi accretion onto a sink (needs `IC_sink/ic_sink`) | `NDIM=3 HYDRO=1 GRAV=1` |
| `sink_merger.nml` | 3D | Merger of two bound sinks (needs `IC_sink/ic_sink`) | `NDIM=3 HYDRO=1 GRAV=1` |
| `agn_jet.nml` | 3D | AGN jet/quasar feedback from a sink (needs `IC_sink/ic_sink`) | `NDIM=3 HYDRO=1 GRAV=1` |

## 4. N-body and cosmology: dark matter only (`GRAV=1 HYDRO=0`)

| Namelist | Dim | Description | Build |
|---|---|---|---|
| `pancake1d.nml` | 1D | Zel'dovich pancake (IC from `utils/py/pancake.py`) | `NDIM=1 MPI=1 UNITS=COSMO GRAV=1 HYDRO=0` |
| `pancake2d.nml` | 2D | 2D pancake (IC from `utils/py/pancake.py --ndim 2`) | `NDIM=2 MPI=1 UNITS=COSMO GRAV=1 HYDRO=0` |
| `dmo.nml` ★ | 3D | Cosmological box, with clump finder (grafic IC) | `NDIM=3 MPI=1 UNITS=COSMO GRAV=1 HYDRO=0` |
| `dmo_gpu.nml` | 3D | Same box, GPU | `NDIM=3 UNITS=COSMO GRAV=1 HYDRO=0 COMPILER=NVHPC NPRE=4` |
| `dmo_zoom.nml` | 3D | Zoom-in (MUSIC grafic IC) | `NDIM=3 MPI=1 UNITS=COSMO HYDRO=0 GRAV=1` |
| `lightcone.nml` | 3D | Cosmological box with lightcone output | `NDIM=3 MPI=1 UNITS=COSMO GRAV=1 HYDRO=0` |
| `clump_finder.nml` | 3D | Clump finding on an existing output (post-processing) | `NDIM=3 MPI=1 UNITS=COSMO HYDRO=0 GRAV=1` |

## 5. Cosmology with gas (`UNITS=COSMO HYDRO=1`)

| Namelist | Dim | Description | Build |
|---|---|---|---|
| `thermal_history.nml` | 1D | Mean-density gas thermal history, z=2000→0, no gravity (neq chemistry + UVB) | `NDIM=1 UNITS=COSMO HYDRO=1 NION=3 INIT=PANCAKE` |
| `pancake1d_gas.nml` | 1D | Pancake with dark matter and gas | `NDIM=1 MPI=1 UNITS=COSMO GRAV=1 HYDRO=1 NPSCAL=1 INIT=PANCAKE` |
| `cosmo.nml` | 3D | Box with cooling and star formation (grafic IC) | `NDIM=3 MPI=1 UNITS=COSMO HYDRO=1 GRAV=1 NPSCAL=2` |
| `cosmo_zoom.nml` | 3D | Zoom-in with cooling and star formation (MUSIC grafic IC) | `NDIM=3 MPI=1 UNITS=COSMO HYDRO=1 GRAV=1 NPSCAL=3` |

## 6. Isolated galaxies and halos (DM + gas, cooling, star formation)

| Namelist | Dim | Description | Build |
|---|---|---|---|
| `dice.nml` | 3D | Isolated disk from a GADGET file (DICE) | `NDIM=3 MPI=1 HYDRO=1 GRAV=1 NPSCAL=2` |
| `merger.nml` | 3D | Isolated disk / galaxy merger (ascii IC) | `NDIM=3 MPI=1 UNITS=MERGER PATCH=../patch/init/merger HYDRO=1 GRAV=1 NPSCAL=2` |
| `halo.nml` | 3D | Cooling NFW halo with feedback | `NDIM=3 MPI=1 UNITS=MERGER PATCH=../patch/init/halo HYDRO=1 GRAV=1 NPSCAL=2` |
| `halo_mhd.nml` | 3D | Same, with MHD (dynamo) | `NDIM=3 MPI=1 MHD=1 UNITS=MERGER PATCH=../patch/init/halo HYDRO=1 GRAV=1 NPSCAL=2` |

## 7. Radiative transfer (`DO_RT=1`, `DO_RTZ=1`)

| Namelist | Dim | Description | Build |
|---|---|---|---|
| `stromgren2d.nml` | 2D | Strömgren sphere | `NDIM=2 DO_RT=1 NRTGRP=1 NION=1 MPI=1` |
| `beam2d.nml` | 2D | Radiation beam from a corner point source | `NDIM=2 DO_RT=1 NRTGRP=1 NION=1 MPI=1` |
| `shadow2d.nml` | 2D | Shadow test (Iliev et al. test 7) | `NDIM=2 DO_RT=1 NRTGRP=1 NION=1 MPI=1` |
| `stromgren2d_rtz.nml` | 2D | Strömgren sphere with all RTZ ions | `NDIM=2 DO_RT=1 DO_RTZ=1 ...`, full ion list in header |
| `rtz_equilibrium_test.nml` | 1D | One-zone RTZ equilibrium cooling / ionization states | `NDIM=1 INIT=RTZEQM DO_RT=1 DO_RTZ=1 ...`, full ion list in header |

## 8. Cosmic rays (`DO_CR=1`)

These reproduce figures of Rosdahl+25 (Cosmic Rays in RAMSES).

| Namelist | Dim | Description | Build |
|---|---|---|---|
| `cr_diffusion_1d.nml` | 1D | CR diffusion (Fig. 2) | `DO_CR=1 NDIM=1 MPI=1` |
| `cr_shock_1d.nml` | 1D | CR shock with streaming (Fig. 4) | `DO_CR=1 NDIM=1 MPI=1` |
| `cr_circ_diffusion_2d.nml` | 2D | Anisotropic diffusion in a looped field (Fig. 3) | `DO_CR=1 NDIM=2 MPI=1 INIT=CR_LOOP` |
| `cr_blast_2d.nml` | 2D | CR-driven blast (Fig. 7) | `DO_CR=1 NDIM=2 MPI=1` |

## Quick reference

**By dimension**

- **1D:** `tube1d`, `sedov1d`, `blast1d`, `advect1d`, `isothermal_shock`,
  `brio_wu`, `dai_woodward`, `alfven_wave`, `pancake1d`, `pancake1d_gas`,
  `thermal_history`, `rtz_equilibrium_test`, `cr_diffusion_1d`, `cr_shock_1d`
- **2D:** `sedov2d`, `double_mach`, `rayleigh_taylor`, `loop`, `ot`, `current_sheet`,
  `pancake2d`, `stromgren2d`, `beam2d`, `shadow2d`, `stromgren2d_rtz`,
  `cr_circ_diffusion_2d`, `cr_blast_2d`
- **3D:** everything else

**GPU-specific namelists** (`COMPILER=NVHPC`, 3D only): `dmo_gpu`, `ot_gpu`,
`sedov3d_amr`. The `cpaw`, `beltrami` and `beltrami_amr` headers also build
with NVHPC but run on the CPU too.

**Need external initial conditions**

| IC | Namelists | How to get it |
|---|---|---|
| grafic box | `dmo`, `dmo_gpu`, `lightcone`, `cosmo` | `./utils/scripts/load_cosmo_ic.sh` |
| grafic zoom | `dmo_zoom`, `cosmo_zoom` | `./utils/scripts/load_zoom_ic.sh` or MUSIC |
| ascii particles | `pancake1d`, `pancake1d_gas`, `pancake2d` | `python3 utils/py/pancake.py` |
| ascii disk | `merger` | `./utils/scripts/load_agora_ic.sh` |
| GADGET disk | `dice` | `./utils/scripts/load_agora_ic.sh` or DICE |
| ascii NFW halo | `halo`, `halo_mhd` | `./utils/scripts/load_nfw_ic.sh` |
| `IC_sink/ic_sink` | `bondi`, `sink_merger`, `agn_jet` | contents given in the header |
| RAMSES output | `clump_finder` | an existing `output_NNNNN` |

**Need FFTW:** `turb3d`, `turb_mhd`.

**Need cooling tables** (`ln -s utils/data data`): `thermal_history` with
equilibrium cooling.
