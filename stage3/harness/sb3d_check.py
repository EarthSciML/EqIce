"""3-D stress-balance check without a run: evaluate sia.esm's u3, v3, w3 and strain heating at the C++
inputs of step n on a window (pre-step H, surface, cell type and enthalpy, the SSA velocity and the
combined basal melt rate), with the EarthSciAST CLI, and compare with the fields the C++ energy step
received (energy/inputs_stepN.nc uvel, vvel, wvel_rel, strain_heating).

usage: python3 sb3d_check.py <step> <i0> <j0> <N> <run dir> [border]
"""
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import stage            # noqa: E402
import dumps            # noqa: E402
from ssa_residual import ESM, read_csv   # noqa: E402

INPUTS = {"H": ("H",), "surface": ("surface",), "mask": ("mask",), "u_slide": ("u",), "v_slide": ("v",), "bmelt": ("bmelt",)}
CHECK = {"u3": "uvel", "v3": "vvel", "w3": "wvel_rel", "strain_heating": "strain_heating"}


def main(n, i0, j0, N, out, border=4):
    os.makedirs(out, exist_ok=True)
    sb = dumps.read_columns("stress_balance", n)
    doc = stage.absolute_refs(json.load(open(os.path.join(stage.STAGE3, "sia.esm"))))
    doc["metaparameters"]["NX"]["default"] = N
    doc["metaparameters"]["NY"]["default"] = N
    V = doc["models"]["SIA"]["variables"]
    for v, (col,) in INPUTS.items():
        V[v]["default"] = stage.window(sb[col], i0, j0, N).tolist()
    V["E"]["default"] = stage.window(dumps.read_netcdf(f"energy/inputs_step{n}.nc", "enthalpy_in"), i0, j0, N).tolist()
    p = os.path.join(out, "sia_check.esm")
    json.dump(doc, open(p, "w"))
    cmd = ["nice", "-n", "19", ESM, "simulate", p, "--format", "csv", "-o", os.path.join(out, "sb3d.csv")]
    for f in CHECK:
        cmd += ["--observed", f]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        print(r.stderr[-3000:])
        return 1
    vals, _ = read_csv(os.path.join(out, "sb3d.csv"), N)
    sl = (slice(border, N - border), slice(border, N - border))
    res = {}
    for f, ncv in CHECK.items():
        a = np.full((N, N, 61), np.nan)
        for idx, v in vals[f].items():
            a[idx[0] - 1, idx[1] - 1, idx[2] - 1] = v
        b = stage.window(dumps.read_netcdf(f"energy/inputs_step{n}.nc", ncv), i0, j0, N)
        err = np.abs(a[sl] - b[sl])
        scale = np.abs(b[sl]).max()
        k = np.unravel_index(np.argmax(err), err.shape)
        res[f] = float(err.max() / scale) if scale > 0 else float(err.max())
        print(f"{f} vs {ncv}: max |diff| {err.max():.3e} at C++ ({k[0] + border + i0},{k[1] + border + j0}, level {k[2]}), "
              f"relative to max |{ncv}| {scale:.3e}: {res[f]:.3e}")
    json.dump(res, open(os.path.join(out, "sb3d_check.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    a = sys.argv[1:]
    sys.exit(main(int(a[0]), int(a[1]), int(a[2]), int(a[3]), a[4], int(a[5]) if len(a) > 5 else 4))
