"""Per-stage drivers for the Test F comparison (EQICE_REQUIREMENTS.md item 24).

A stage runs the components of one IceModel::step stage alone, on a window of the grid, from the
C++ inputs of that stage at step n, and compares its outputs with the C++ outputs. The run directory
holds copies of the components whose parameter and state defaults are the windowed dump fields (the
test-data injection the integrator's API does not offer yet), a wrapper document mounting them, and a
run config; it is planned with EarthSciIntegrator's Rust planner (plan_one) and run with its Rust
runtime (run_plan). Comparisons skip a border of the window, whose periodic wrap is not the grid's.

usage: python3 stage.py <stage> <step> <i0> <j0> <N> <run dir> [border]
  stages: sia_flow, source, ssa, energy_age, hydrology (the last two need maps: EarthSciIntegrator m4b-maps-limits)
Nothing here runs at Test F scale unless N = 31 is asked for.
"""
import json
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STAGE3 = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import dumps        # noqa: E402
import dump_map     # noqa: E402

TARGET = os.environ.get("EQICE_ESI_TARGET", "/scratch.local/ctessum/eqice-rw-target-maps/release/examples")
DT = 31536000.0

COMPONENTS = {"ssa": ("ssa.esm", "SSA"), "sia": ("sia.esm", "SIA"), "geometry": ("geometry.esm", "Geometry"),
              "sources": ("mass_sources.esm", "MassSources"), "energy": ("energy.esm", "Enthalpy"), "age": ("age.esm", "Age"),
              "hydrology": ("hydrology.esm", "Routing"), "bed": ("bed.esm", "PointwiseIsostasy")}


def vm(a, b):
    return {"type": "variable_map", "from": a, "to": b, "transform": "param_to_var"}


STAGES = {
    "sia_flow": {
        "mounts": ["sia", "geometry"],
        "couplings": [vm("geometry.H", "sia.H"), vm("geometry.surface", "sia.surface"), vm("geometry.mask", "sia.mask"),
                      vm("sia.q_x", "geometry.q_x"), vm("sia.q_y", "geometry.q_y")],
        "inputs": dump_map.FLOW_INPUTS, "outputs": dump_map.FLOW_OUTPUTS,
        "operators": {"flow": {"select": {"components": ["geometry"]}, "bind_dt": {"geometry.dt": "leaf"}}},
        "schedule": {"leaf": "flow", "alg": "ForwardEuler", "dt": "step"},
        "border": 4,
    },
    "source": {
        "mounts": ["sources"],
        "couplings": [],
        "inputs": dump_map.SOURCE_INPUTS, "outputs": dump_map.SOURCE_OUTPUTS,
        "derived_inputs": {"sources.mask": "mask_of:sources.H"},
        "operators": {"source": {"select": {"components": ["sources"]}, "bind_dt": {"sources.dt": "leaf"}}},
        "schedule": {"leaf": "source", "alg": "ForwardEuler", "dt": "step"},
        "border": 0,
    },
    "energy_age": {
        "mounts": ["energy", "age"],
        "couplings": [],
        "inputs": dump_map.ENERGY_INPUTS, "outputs": dump_map.ENERGY_OUTPUTS,
        "operators": "from_run_config:thermal_columns,thermal_explicit,energy_boundary,energy_post",
        "schedule": "from_run_config:energy_boundary..energy_post",
        "border": 1,
    },
    "hydrology": {
        "mounts": ["hydrology"],
        "couplings": [],
        "inputs": dump_map.HYDROLOGY_INPUTS, "outputs": dump_map.HYDROLOGY_OUTPUTS,
        "operators": {"hydrology": {"select": {"components": ["hydrology"]}, "bind_dt": {"hydrology.dt": "leaf"}},
                      "hydrology_clip": {"map": {"hydrology.W": "hydrology.W_bounded", "hydrology.W_till": "hydrology.W_till_bounded"}}},
        "schedule": {"subcycle": {"sequence": [{"leaf": "hydrology", "alg": "ForwardEuler", "dt": "step"}, {"map": "hydrology_clip"}]},
                     "limits": ["hydrology.cfl", "hydrology.diffusive", {"max": "365 day"}]},
        "border": 4,
    },
    "bed": {
        "mounts": ["bed"],
        "couplings": [],
        "inputs": dump_map.BED_INPUTS, "outputs": dump_map.BED_OUTPUTS,
        "operators": "from_run_config:bed_load,bed_deformation",
        "schedule": {"sequence": [{"leaf": "bed_load", "alg": "ForwardEuler", "dt": "step"},
                                  {"every": {"map": "bed_deformation"}, "period": "365 day"}]},
        "border": 0,
    },
    "ssa": {
        "mounts": ["ssa"],
        "couplings": [],
        "inputs": dump_map.SSA_INPUTS, "outputs": {},
        "operators": "from_run_config:ssa",
        "schedule": "from_run_config:node:ssa_solve",
        "border": 0,
        "print": ["ssa.u", "ssa.v"],
    },
}


def read_field(src, field, n):
    if src[0] == "csv_prev":
        if n == 1:
            return np.zeros_like(dumps.read_columns(src[1], 1, src[2])[field])
        return dumps.read_columns(src[1], n - 1, src[2])[field]
    if src[0] == "csv":
        return dumps.read_columns(src[1], n, src[2])[field]
    return dumps.read_netcdf(src[1].format(n=n), field)


def window(a, i0, j0, N):
    return a[i0:i0 + N, j0:j0 + N, ...]


def absolute_refs(doc):
    for m in doc.get("models", {}).values():
        for imp in m.get("operator_imports", []):
            imp["ref"] = os.path.normpath(os.path.join(STAGE3, imp["ref"]))
    return doc


def from_run_config(st):
    """Stages that run a stretch of eqice.run.json take its operators and schedule nodes as they are."""
    rc = json.load(open(os.path.join(STAGE3, "eqice.run.json")))
    st = dict(st)
    if isinstance(st["operators"], str):
        names = st["operators"].split(":", 1)[1].split(",")
        st["operators"] = {k: rc["operators"][k] for k in names}
    if isinstance(st["schedule"], str) and ":node:" in st["schedule"]:
        nid = st["schedule"].split(":node:", 1)[1]
        st["schedule"] = next(n for n in rc["schedule"]["sequence"] if n.get("id") == nid)
    elif isinstance(st["schedule"], str):
        a, b = st["schedule"].split(":", 1)[1].split("..")
        seq = rc["schedule"]["sequence"]
        ia = next(i for i, n in enumerate(seq) if n.get("map") == a)
        ib = next(i for i, n in enumerate(seq) if n.get("map") == b)
        st["schedule"] = {"sequence": seq[ia:ib + 1]}
    st["axes"] = rc["axes"]
    return st


def materialize(name, n, i0, j0, N, out):
    st = from_run_config(STAGES[name])
    os.makedirs(out, exist_ok=True)
    values = {}
    for var, (src, field) in st["inputs"].items():
        values[var] = window(read_field(src, field, n), i0, j0, N)
    for var, how in st.get("derived_inputs", {}).items():
        H = values[how.split(":", 1)[1]]
        values[var] = np.where(H > 0.01, 2.0, 0.0)   # flat bed at sea level: grounded ice or ice-free land
    models = {}
    for comp in st["mounts"]:
        f, mname = COMPONENTS[comp]
        doc = absolute_refs(json.load(open(os.path.join(STAGE3, f))))
        V = doc["models"][mname]["variables"]
        for var, a in values.items():
            c, v = var.split(".", 1)
            if c == comp:
                assert v in V, var
                V[v]["default"] = a.tolist()
        path = os.path.join(out, f)
        json.dump(doc, open(path, "w"))
        b = {"NX": "NX", "NY": "NY", "NZ": "NZ"}
        if "NZF" in doc.get("metaparameters", {}):
            b["NZF"] = "NZF"
        models[comp] = {"ref": path, "model": mname, "bindings": b}
    wrapper = {
        "esm": "2.6.0",
        "metadata": {"name": f"eqice_stage_{name}", "description": f"Test F stage {name}, step {n}, window ({i0}, {j0}) + {N}."},
        "metaparameters": {"NX": {"type": "integer", "default": N}, "NY": {"type": "integer", "default": N},
                           "NZ": {"type": "integer", "default": 61}, "NZF": {"type": "integer", "default": 62}},
        "index_sets": {"x": {"kind": "interval", "size": "NX"}, "y": {"kind": "interval", "size": "NY"},
                       "zlev": {"kind": "interval", "size": "NZ"}, "face": {"kind": "interval", "size": 2},
                       "lev_f": {"kind": "interval", "size": "NZF"}},
        "models": models,
        "coupling": st["couplings"],
    }
    json.dump(wrapper, open(os.path.join(out, "stage.esm"), "w"), indent=1)
    rc = {"esm_integrator": "0.1.0", "model": "stage.esm", "axes": st.get("axes", {"horizontal": ["x", "y"], "vertical": "zlev"}),
          "time": {"start": 0, "duration": DT}, "operators": st["operators"], "schedule": st["schedule"],
          "step": {"dt": DT}}
    json.dump(rc, open(os.path.join(out, "stage.run.json"), "w"), indent=1)
    return values


def run(name, n, i0, j0, N, out, border=None):
    st = from_run_config(STAGES[name])
    border = st["border"] if border is None else border
    materialize(name, n, i0, j0, N, out)
    plan = os.path.join(out, "plan")
    p = subprocess.run(["nice", "-n", "19", os.path.join(TARGET, "plan_one"), os.path.join(out, "stage.run.json"), plan],
                       capture_output=True, text=True)
    print(p.stdout.strip(), p.stderr.strip()[-2000:])
    if p.returncode:
        return 1
    show = list(st["outputs"]) + st.get("print", [])
    r = subprocess.run(["nice", "-n", "19", os.path.join(TARGET, "run_plan"), plan] + show, capture_output=True, text=True)
    open(os.path.join(out, "run.log"), "w").write(r.stdout + r.stderr)
    if r.returncode:
        print(r.stderr[-3000:])
        return 1
    got = {}
    for line in r.stdout.splitlines():
        m = re.match(r"^(\S+) = \[(.*)\]$", line)
        if m:
            a = np.array([float(x) for x in m.group(2).split(",")])
            got[m.group(1)] = a.reshape((N, N) if a.size == N * N else (N, N, a.size // (N * N)), order="F")
    for line in r.stdout.splitlines():
        if not re.match(r"^(\S+) = \[", line):
            print(line[:400])
    worst = {}
    for var, (src, field) in st["outputs"].items():
        ref = window(read_field(src, field, n), i0, j0, N)
        a, b = got[var], ref
        sl = (slice(border, N - border), slice(border, N - border)) + ((slice(None),) if a.ndim == 3 else ())
        err = np.abs(a[sl] - b[sl])
        rel = err / np.maximum(np.abs(b[sl]), 1e-300)
        k = np.unravel_index(np.argmax(err), err.shape)
        worst[var] = (float(err.max()), float(rel.max()))
        scale = np.abs(b[sl]).max()
        print(f"{var} vs {field}: max |diff| {err.max():.3e} (C++ cell {k[0] + border + i0},{k[1] + border + j0}{', level ' + str(k[2]) if len(k) > 2 else ''}), "
              f"relative to max |{field}| {scale:.3e}: {err.max() / scale if scale else 0:.3e}, max pointwise rel {rel.max():.3e}, "
              f"over {err.size} cells")
    for var in st.get("print", []):
        if var in got:
            print(f"{var}: min {got[var].min():.6e} max {got[var].max():.6e}")
    json.dump(worst, open(os.path.join(out, "compare.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    a = sys.argv[1:]
    sys.exit(run(a[0], int(a[1]), int(a[2]), int(a[3]), int(a[4]), a[5], int(a[6]) if len(a) > 6 else None))
