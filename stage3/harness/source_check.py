"""Source-step check without a run: evaluate mass_sources.esm's effective SMB and BMB increments at the
C++ inputs of the source step of step n on a window, with the EarthSciAST CLI, and compare with
geometry/columns.csv (tsmb, bsmb). The step is pointwise, so no border is needed.

usage: python3 source_check.py <step> <i0> <j0> <N> <run dir>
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


def main(n, i0, j0, N, out):
    os.makedirs(out, exist_ok=True)
    doc = stage.absolute_refs(json.load(open(os.path.join(stage.STAGE3, "mass_sources.esm"))))
    doc["metaparameters"]["NX"]["default"] = N
    doc["metaparameters"]["NY"]["default"] = N
    m = doc["models"]["MassSources"]
    V = m["variables"]
    vals = {v: stage.window(stage.read_field(s, f, n), i0, j0, N) for v, (s, f) in dump_map.SOURCE_INPUTS.items()}
    for var, a in vals.items():
        V[var.split(".", 1)[1]]["default"] = a.tolist()
    V["mask"]["default"] = np.where(vals["sources.H"] > 0.01, 2.0, 0.0).tolist()  # flat bed at sea level
    V["H"]["type"] = "parameter"
    m["equations"] = [e for e in m["equations"] if not (isinstance(e["lhs"], dict) and e["lhs"].get("op") == "D")]
    p = os.path.join(out, "source_check.esm")
    json.dump(doc, open(p, "w"))
    r = subprocess.run(["nice", "-n", "19", ESM, "simulate", p, "--format", "csv", "-o", os.path.join(out, "source_check.csv"),
                        "--observed", "dH_SMB", "--observed", "dH_BMB"], capture_output=True, text=True)
    if r.returncode:
        print(r.stderr[-2000:])
        return 1
    vv, _ = read_csv(os.path.join(out, "source_check.csv"), N)
    g = dumps.read_columns("geometry", n)
    res = {}
    for name, col in (("dH_SMB", "tsmb"), ("dH_BMB", "bsmb")):
        a = np.full((N, N), np.nan)
        for idx, v in vv[name].items():
            a[idx[0] - 1, idx[1] - 1] = v
        err = np.abs(a - stage.window(g[col], i0, j0, N))
        res[col] = float(err.max())
        print(f"{name} vs dump {col}: max |diff| {err.max():.3e} m over {err.size} cells")
    json.dump(res, open(os.path.join(out, "source_check.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    a = sys.argv[1:]
    sys.exit(main(int(a[0]), int(a[1]), int(a[2]), int(a[3]), a[4]))
