#!/bin/bash
# Build with NDIM=3 MPI=1 HYDRO=1 GRAV=1. Run from the repository root.
# An off-centre analytic density avoids particle deposition order effects.
set -eu
exe="$PWD/bin/ramses3d"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

for h in 0 300 100000; do
    mkdir "$work/$h"
    cat > "$work/$h/input.nml" <<EOF
&RUN_PARAMS
 hydro=.true., poisson=.true., nstepmax=3, ncontrol=1, nremap=1, debug=.true.
/
&AMR_PARAMS
 levelmin=6, levelmax=6, ngridmax=32000, nhalomax=$h
/
&INIT_PARAMS
 nregion=1, region_type='square', x_center=0.5, y_center=0.5, z_center=0.5
 length_x=100., length_y=100., length_z=100., d_region=1., p_region=1.
/
&HYDRO_PARAMS
 gamma=1.666666666666667d0
/
&POISSON_PARAMS
 gravity_test=.true., gravity_params=0.04d0,0.41d0,0.38d0,0.53d0, epsilon=1.d-8
/
&BOUNDARY_PARAMS
 periodic=3*.false., bound_levelmin=3, box_size=1.
 box_xmin=1, box_ymin=1, box_zmin=1, box_xmax=-1, box_ymax=-1, box_zmax=-1
 nbound=6, bound_dir=1,1,2,2,3,3, bound_type=6*2, bound_shift=1,-1,1,-1,1,-1
 bound_xmin=0,-1,0,0,0,0, bound_xmax=1,0,0,0,0,0
 bound_ymin=1,1,0,-1,0,0, bound_ymax=-1,-1,1,0,0,0
 bound_zmin=1,1,1,1,0,-1, bound_zmax=-1,-1,-1,-1,1,0
/
&OUTPUT_PARAMS
 tend=100., foutput=1, nfile=1, output_grav=.true.
/
EOF
    (cd "$work/$h" && mpiexec -n "${1:-4}" "$exe" input.nml > run.log)
    grep -q 'Run completed' "$work/$h/run.log"
    if grep -q 'failed to converge' "$work/$h/run.log"; then exit 1; fi
done

cd "$work/0"
for file in output_0000{1..4}/{amr,grav,hydro}.00001; do
    cmp "$file" "../300/$file"
    cmp "$file" "../100000/$file"
done
