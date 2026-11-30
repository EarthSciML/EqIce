"""SSA check without a solve: evaluate the momentum residuals g_u, g_v of ssa.esm at PISM's converged
velocity of step n on a window of the grid, with the EarthSciAST CLI.

A diagnostic copy of the SSA component is written in which u and v are parameters holding the dumped
SSA velocity (so the two implicit equations are dropped), and every other input holds its dump field
(dump_map.SSA_INPUTS). `esm simulate` evaluates the observeds once. At PISM's solution g is zero up to
the Picard and Krylov tolerances; it is reported relative to the driving stress. Cells whose geometry
cell type is not icy are skipped (there the dump holds the extrapolated velocity, not u). Also compares
the state-only observeds (driving stress, hardness) and nuH at the converged velocity with the dump.

usage: python3 ssa_residual.py <step> <i0> <j0> <N> <run dir> [border]
"""
import csv
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import stage       # noqa: E402
import dumps       # noqa: E402
import dump_map    # noqa: E402

ESM = os.environ.get("EQICE_ESM_CLI", "/scratch.local/ctessum/eqice-rw-tools/esm-cli-0.17.0-linux-x64/esm")


def main(n, i0, j0, N, out, border=3):
    os.makedirs(out, exist_ok=True)
    doc = stage.absolute_refs(json.load(open(os.path.join(stage.STAGE3, "ssa.esm"))))
    doc["metaparameters"]["NX"]["default"] = N
    doc["metaparameters"]["NY"]["default"] = N
    m = doc["models"]["SSA"]
    V = m["variables"]
    for var, (src, field) in dump_map.SSA_INPUTS.items():
        V[var.split(".", 1)[1]]["default"] = stage.window(stage.read_field(src, field, n), i0, j0, N).tolist()
    sb = dumps.read_columns("stress_balance", n)
    for w in ("u", "v"):
        V[w]["type"] = "parameter"
        V[w]["default"] = stage.window(sb[w], i0, j0, N).tolist()
    m["equations"] = [e for e in m["equations"] if e["lhs"] != 0.0]
    for e in m["equations"]:
        e.pop("_comment", None)
    path = os.path.join(out, "ssa_check.esm")
    json.dump(doc, open(path, "w"))
    # one call per shape: --format csv writes one row set
    for tag, fields in (("2d", ["g_u", "g_v", "taud_x", "taud_y", "hardness_x", "hardness_y", "beta", "mask"]), ("faces", ["nuH"])):
        cmd = ["nice", "-n", "19", ESM, "simulate", path, "--format", "csv", "-o", os.path.join(out, f"ssa_check_{tag}.csv")]
        for f in fields:
            cmd += ["--observed", f]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            print(r.stdout[-2000:], r.stderr[-4000:])
            return 1
    return report(n, i0, j0, N, out, border, sb)


def read_csv(path, N):
    f2 = {}
    with open(path) as f:
        rows = list(csv.reader(f))
    hdr = rows[0]
    for name in hdr:
        if not name.startswith("i"):
            f2[name] = {}
    for r in rows[1:]:
        idx = tuple(int(float(r[k])) for k, h in enumerate(hdr) if h.startswith("i") and h[1:].isdigit())
        for k, h in enumerate(hdr):
            if h in f2 and r[k] != "":
                f2[h][idx] = float(r[k])
    return f2, hdr


def report(n, i0, j0, N, out, border, sb):
    vals, _ = read_csv(os.path.join(out, "ssa_check_2d.csv"), N)
    vals.update(read_csv(os.path.join(out, "ssa_check_faces.csv"), N)[0])
    def grid(name, face=None):
        a = np.full((N, N), np.nan)
        for idx, v in vals[name].items():
            if face is None and len(idx) == 2:
                a[idx[0] - 1, idx[1] - 1] = v
            elif face is not None and len(idx) == 3 and idx[2] == face:
                a[idx[0] - 1, idx[1] - 1] = v
        return a
    sl = (slice(border, N - border), slice(border, N - border))
    icy = np.isin(stage.window(sb["mask"], i0, j0, N), (2.0, 3.0))[sl]
    res = {}
    for g, td in (("g_u", "taud_x"), ("g_v", "taud_y")):
        G, T = grid(g)[sl], grid(td)[sl]
        gmax = np.abs(np.where(icy, G, 0.0)).max()
        scale = np.abs(np.where(icy, T, 0.0)).max()
        res[g] = float(gmax / scale) if scale > 0 else float(gmax)
        print(f"{g}: max |g| {gmax:.3e} Pa over {int(icy.sum())} icy interior cells; relative to max |{td}| {scale:.3e} Pa: {res[g]:.3e}")
    for name, col, face in (("taud_x", "taud_x", None), ("taud_y", "taud_y", None), ("hardness_x", "hardness_x", None),
                            ("hardness_y", "hardness_y", None), ("nuH", "nuH_x", 1), ("nuH", "nuH_y", 2)):
        a = grid(name, face)[sl]
        b = stage.window(sb[col], i0, j0, N)[sl]
        err = np.abs(a - b)
        rel = err / np.maximum(np.abs(b), 1e-300)
        k = np.unravel_index(np.argmax(rel), rel.shape)
        res[col] = float(rel.max())
        print(f"{name}{'' if face is None else f'[face {face}]'} vs dump {col}: max rel {rel.max():.3e} (C++ cell {k[0] + border + i0},{k[1] + border + j0})")
    json.dump(res, open(os.path.join(out, "ssa_check.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    a = sys.argv[1:]
    sys.exit(main(int(a[0]), int(a[1]), int(a[2]), int(a[3]), a[4], int(a[5]) if len(a) > 5 else 3))
