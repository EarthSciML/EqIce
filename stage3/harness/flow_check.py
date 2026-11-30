"""Flow-step check without a run: evaluate geometry.esm's flow increment (dH_flow, div_Q) with the SIA
flux of sia.esm on a window, at the C++ inputs of the flow step of step n, with the EarthSciAST CLI, and
compare with geometry/columns.csv (dH_flow, flux_divergence).

Diagnostic copies are written in which H is a parameter (the thickness tendency is dropped), inputs hold
the dump fields (dump_map.FLOW_INPUTS), dt is the step's dt, and a wrapper couples them as eqice.esm does.

usage: python3 flow_check.py <step> <i0> <j0> <N> <run dir> [border]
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
import dump_map         # noqa: E402
from ssa_residual import ESM, read_csv   # noqa: E402


def main(n, i0, j0, N, out, border=4):
    os.makedirs(out, exist_ok=True)
    values = {var: stage.window(stage.read_field(src, f, n), i0, j0, N) for var, (src, f) in dump_map.FLOW_INPUTS.items()}
    mounts = {}
    for comp in ("sia", "geometry"):
        f, mname = stage.COMPONENTS[comp]
        doc = stage.absolute_refs(json.load(open(os.path.join(stage.STAGE3, f))))
        m = doc["models"][mname]
        V = m["variables"]
        for var, a in values.items():
            c, v = var.split(".", 1)
            if c == comp:
                V[v]["default"] = a.tolist()
        if comp == "geometry":
            V["H"]["type"] = "parameter"
            m["equations"] = [e for e in m["equations"] if not (isinstance(e["lhs"], dict) and e["lhs"].get("op") == "D")]
        for e in m["equations"]:
            e.pop("_comment", None)
        path = os.path.join(out, f)
        json.dump(doc, open(path, "w"))
        mounts[comp] = {"ref": path, "model": mname, "bindings": {"NX": "NX", "NY": "NY", "NZ": "NZ"}}
    vm = lambda a, b: {"type": "variable_map", "from": a, "to": b, "transform": "param_to_var"}
    wrapper = {"esm": "2.6.0", "metadata": {"name": "flow_check", "description": "diagnostic"},
               "metaparameters": {"NX": {"type": "integer", "default": N}, "NY": {"type": "integer", "default": N},
                                  "NZ": {"type": "integer", "default": 61}},
               "index_sets": {"x": {"kind": "interval", "size": "NX"}, "y": {"kind": "interval", "size": "NY"},
                              "zlev": {"kind": "interval", "size": "NZ"}},
               "models": mounts,
               "coupling": [vm("geometry.H", "sia.H"), vm("geometry.surface", "sia.surface"), vm("geometry.mask", "sia.mask"),
                            vm("sia.q_x", "geometry.q_x"), vm("sia.q_y", "geometry.q_y")]}
    path = os.path.join(out, "flow_check.esm")
    json.dump(wrapper, open(path, "w"), indent=1)
    cmd = ["nice", "-n", "19", ESM, "simulate", path, "--format", "csv", "-o", os.path.join(out, "flow_check.csv")]
    for f in ("geometry.dH_flow", "geometry.div_Q", "sia.D_x", "sia.q_x", "geometry.mask"):
        cmd += ["--observed", f]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        print(r.stdout[-2000:], r.stderr[-4000:])
        return 1
    vals, _ = read_csv(os.path.join(out, "flow_check.csv"), N)
    def grid(name):
        a = np.full((N, N), np.nan)
        for idx, v in vals[name].items():
            a[idx[0] - 1, idx[1] - 1] = v
        return a
    g = dumps.read_columns("geometry", n)
    sl = (slice(border, N - border), slice(border, N - border))
    res = {}
    for name, col in (("geometry.dH_flow", "dH_flow"), ("geometry.div_Q", "flux_divergence")):
        a, b = grid(name)[sl], stage.window(g[col], i0, j0, N)[sl]
        err = np.abs(a - b)
        scale = np.abs(b).max()
        k = np.unravel_index(np.argmax(err), err.shape)
        res[col] = float(err.max() / scale) if scale > 0 else float(err.max())
        print(f"{name} vs dump {col}: max |diff| {err.max():.3e} (C++ cell {k[0] + border + i0},{k[1] + border + j0}), "
              f"relative to max |{col}| {scale:.3e}: {res[col]:.3e}, over {err.size} cells")
    json.dump(res, open(os.path.join(out, "flow_check.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    a = sys.argv[1:]
    sys.exit(main(int(a[0]), int(a[1]), int(a[2]), int(a[3]), a[4], int(a[5]) if len(a) > 5 else 4))
