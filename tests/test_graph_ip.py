"""Compare fine-level CG potentials and forces on a small periodic, partially refined mesh.

Run: python3 tests/test_graph_ip.py /path/to/ramses3d [--ranks 4]
Requires a 3D CPU MPI build with GRAV=1. Uses one temporary directory per invocation.
"""

import argparse
import math
from pathlib import Path
import re
import shlex
import struct
import subprocess
import tempfile

NML = """&RUN_PARAMS
 pic=.true., poisson=.true., hydro=.false., nstepmax=3, ncontrol=1, nsubcycle=2*1
/
&INIT_PARAMS
 filetype='ascii', initfile(1)='..'
/
&AMR_PARAMS
 levelmin=3, levelmax=4, ngridmax=8192, npartmax=2048, ncachemax=1024, nexpand=2*0
/
&REFINE_PARAMS
 m_refine=3.5, mass_sph=0.0013717421124828531
/
&POISSON_PARAMS
 epsilon=1.d-8, cg_levelmin=4
 {switch}
/
&OUTPUT_PARAMS
 foutput=1, nfile=1, tend=100., output_grav=.true.
/
"""


def write_particles(path):
    with path.open("w") as out:
        for i in range(9):
            for j in range(9):
                for k in range(9):
                    x, y, z = [(v - 4) * 0.042 for v in (i, j, k)]
                    mass = (1.0 + 0.17 * math.sin(i + 2*j + 3*k)) / 729
                    print(x, y, z, 0.0, 0.0, 0.0, mass, file=out)


def snapshot(folder):
    info = dict(line.split("=", 1) for line in (folder / "info.txt").read_text().splitlines() if "=" in line)
    meta = {k.strip(): v.strip() for k, v in info.items()}
    with (folder / "amr.00001").open("rb") as amr, (folder / "grav.00001").open("rb") as grav:
        assert struct.unpack("=3i", amr.read(12)) == (3, 3, 4)
        assert struct.unpack("=4i", grav.read(16)) == (3, 4, 3, 4)
        counts = struct.unpack("=2i", amr.read(8))
        assert counts == struct.unpack("=2i", grav.read(8))
        assert 0 < counts[1] < 8**3, "expected a partially refined level"
        fields = {}
        for level, count in enumerate(counts, 3):
            for _ in range(count):
                key = (level,) + struct.unpack("=4i", amr.read(16))
                assert key not in fields
                fields[key] = struct.unpack("=32f", grav.read(128))
        assert not amr.read(1) and not grav.read(1)
    return int(meta["nstep_coarse"]), float(meta["time"]), fields


def run(binary, directory, switch, launcher):
    directory.mkdir()
    (directory / "input.nml").write_text(NML.format(switch=switch))
    log = subprocess.run(launcher + [str(binary), "input.nml"], cwd=directory,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=180)
    if log.returncode or "Run completed" not in log.stdout or "failed to converge" in log.stdout:
        raise RuntimeError(log.stdout[-4000:])
    errors = [float(value) for value in re.findall(
        r"Level=\s*4\s+Step=\s*\d+\s+Error=\s*\S+\s+(\S+)", log.stdout)]
    assert errors and all(math.isfinite(e) and 0 <= e <= 1.001e-8 for e in errors), errors
    closed = sorted(directory.glob("output_[0-9][0-9][0-9][0-9][0-9]"))
    assert closed, "missing snapshots"
    return snapshot(closed[-1])


def compare(ref, candidate, tolerance):
    step, t, a = ref
    other_step, other_t, b = candidate
    assert step == other_step and step > 0
    assert math.isclose(t, other_t, rel_tol=tolerance, abs_tol=0.0), (t, other_t)
    assert a.keys() == b.keys(), "AMR oct keys or refinement masks differ"
    for name, components in (("phi", slice(0, 8)), ("g", slice(8, 32))):
        pairs = [(x, y) for key in a if key[0] == 4
                 for x, y in zip(a[key][components], b[key][components])]
        norm = sum(x*x for x, _ in pairs)
        assert norm > 0
        diff = math.sqrt(sum((x-y)**2 for x, y in pairs) / norm)
        assert diff <= tolerance, (name, diff, tolerance)
        print(f"{name} relative L2 = {diff:.4e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--baseline", type=Path, help="optionally compare the default path to an upstream build")
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--launcher", default="mpiexec", help="MPI launcher, optionally with binding flags")
    args = parser.parse_args()
    launcher = shlex.split(args.launcher) + ["-n", str(args.ranks)]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        write_particles(root / "ic_part")
        default = run(args.binary.resolve(), root / "default", "", launcher)
        if args.baseline:
            compare(run(args.baseline.resolve(), root / "upstream", "", launcher), default, 0.0)
        graph = run(args.binary.resolve(), root / "graph", "cg_graph_ip=.true.", launcher)
        compare(default, graph, 2e-6)
