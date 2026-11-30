"""Test F gate driver (EQICE_REQUIREMENTS.md item 24): every stage of every one of the 5 steps from the
C++ inputs of that stage, plus the chained run, compared with the C++ dumps with per-field tolerances.

  python3 testf.py stages  <out dir> [N]   per-stage runs at full size (N = 31; a smaller N runs the
                                           centre window, for testing the driver)
  python3 testf.py chained <out dir> [N]   eqice.esm with eqice.run.json from the data-fed initial state,
                                           ending after 1, 2, ..., 5 years, compared with each step's dump
  python3 testf.py all     <out dir> [N]

The integrator binaries come from $EQICE_ESI_TARGET (plan_one, run_plan of EarthSciIntegrator
m4b-eqice-planner or later). Results go to <out dir>/report.json and the log. Run it at full size as a
Slurm job (testf.sbatch), not on a login or shared node.
"""
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dumps   # noqa: E402
import stage   # noqa: E402

STAGE3 = stage.STAGE3
STEPS = range(1, 6)
YEAR = 31536000.0

# Per-field tolerances, relative to the largest |value| of the field over the compared cells, set from the
# window checks (PROGRESS.md): round-off where the model reproduces PISM's arithmetic; the SSA velocity
# from the Picard stopping test on nuH (1e-4); W, which goes through many adaptive hydrology substeps.
TOL = {
    "geometry.H": 1e-12, "sources.H": 1e-12, "energy.E": 1e-13, "age.age": 1e-13, "energy.bmelt": 1e-12,
    "hydrology.W": 1e-8, "hydrology.W_till": 1e-12, "ssa.u": 1e-3, "ssa.v": 1e-3,
    "bed.topg": 1e-9, "yield_stress.tauc": 1e-12,
}

STAGES = ["ssa", "sia_flow", "source", "energy_age", "hydrology", "bed"]
# the stages that need no solve node and no adaptive subcycle (runnable with EarthSciIntegrator b9dc46a)
READY = ["sia_flow", "source", "energy_age", "bed"]


def full_window(N):
    i0 = (31 - N) // 2
    return i0, i0


def run_stages(out, N, names=None):
    i0, j0 = full_window(N)
    results = {}
    for n in STEPS:
        for name in names or [s for s in os.environ.get("EQICE_TESTF_STAGES", ",".join(STAGES)).split(",") if s]:
            d = os.path.join(out, f"stage_{name}_step{n}")
            t0 = time.time()
            border = 0 if N == 31 else None
            rc = stage.run(name, n, i0, j0, N, d, border)
            r = {"returncode": rc, "seconds": round(time.time() - t0, 2)}
            cj = os.path.join(d, "compare.json")
            if rc == 0 and os.path.exists(cj):
                r["max_abs_rel"] = json.load(open(cj))
            if name == "ssa" and rc == 0:
                r.update(compare_ssa(d, n, i0, j0, N))
            results[f"{name}/step{n}"] = r
            print(name, n, json.dumps(r), flush=True)
    return results


def compare_ssa(d, n, i0, j0, N):
    """SSA velocity against the dump at icy cells (the dump holds the extrapolated velocity), and the
    Picard iteration count against stress_balance/picard/columns.csv."""
    got = parse(open(os.path.join(d, "run.log")).read(), N)
    sb = dumps.read_columns("stress_balance", n)
    icy = np.isin(stage.window(sb["mask"], i0, j0, N), (2.0, 3.0))
    out = {}
    for var, col in (("ssa.u", "u"), ("ssa.v", "v")):
        ref = stage.window(sb[col], i0, j0, N)
        err = np.abs(np.where(icy, got[var] - ref, 0.0)).max()
        scale = np.abs(np.where(icy, ref, 0.0)).max()
        out[var] = [float(err), float(err / scale) if scale else 0.0]
    m = re.search(r"iterations: (\d+)", open(os.path.join(d, "run.log")).read())
    out["picard_iterations"] = int(m.group(1)) if m else None
    pic = os.path.join(dumps.DUMPS, "stress_balance", "picard", "columns.csv")
    rows = [l.split(",") for l in open(pic) if not l.startswith("#")]
    out["picard_iterations_cpp"] = max(int(r[1]) for r in rows if int(r[0]) == n)
    return out


def parse(text, N):
    got = {}
    for line in text.splitlines():
        m = re.match(r"^(\S+) = \[(.*)\]$", line)
        if m:
            a = np.array([float(x) for x in m.group(2).split(",")])
            got[m.group(1)] = a.reshape((N, N) if a.size == N * N else (N, N, a.size // (N * N)), order="F")
    return got


def check_calving(out, N):
    """front_retreat's source (float kill, thickness calving) evaluated with the EarthSciAST CLI on the C++
    thickness after the flow step, against the thickness after front retreat (geometry/columns.csv)."""
    from ssa_residual import ESM, read_csv
    i0, j0 = full_window(N)
    res = {}
    for n in STEPS:
        g = dumps.read_columns("geometry", n)
        doc = stage.absolute_refs(json.load(open(os.path.join(STAGE3, "calving.esm"))))
        doc["metaparameters"]["NX"]["default"] = N
        doc["metaparameters"]["NY"]["default"] = N
        V = doc["models"]["Calving"]["variables"]
        H = stage.window(g["H_flow"], i0, j0, N)
        V["H"]["default"] = H.tolist()
        V["mask"]["default"] = np.where(H > 0.01, 2.0, 0.0).tolist()   # flat bed at sea level
        d = os.path.join(out, f"calving_step{n}")
        os.makedirs(d, exist_ok=True)
        p = os.path.join(d, "calving.esm")
        json.dump(doc, open(p, "w"))
        r = subprocess.run(["nice", "-n", "19", ESM, "simulate", p, "--format", "csv", "-o", os.path.join(d, "out.csv"), "--observed", "H_calved"],
                           capture_output=True, text=True)
        if r.returncode:
            res[f"step{n}"] = {"error": r.stderr[-2000:]}
            continue
        vals, _ = read_csv(os.path.join(d, "out.csv"), N)
        a = np.full((N, N), np.nan)
        for idx, v in vals["H_calved"].items():
            a[idx[0] - 1, idx[1] - 1] = v
        err = float(np.abs(a - stage.window(g["H_calving"], i0, j0, N)).max())
        res[f"step{n}"] = {"max_abs": err, "pass": err == 0.0}
        print("calving", n, res[f"step{n}"], flush=True)
    return res


CHAINED = {  # model variable -> (dump source, field) at the end of step n
    "geometry.H": (("csv", "geometry", None), "H_out"),
    "energy.E": (("nc", "energy/inputs_step{n}.nc"), "enthalpy"),
    "age.age": (("nc", "age/inputs_step{n}.nc"), "age"),
    "bed.topg": (("csv", "bed", None), "topg_out"),
    "yield_stress.tauc": (("csv", "basal_strength", None), "tauc"),
    "hydrology.W": (("csv", "hydrology", None), "W_out"),
    "hydrology.W_till": (("csv", "hydrology", None), "W_till_out"),
    "energy.bmelt": (("csv", "energy", "energy/basal_melt_rate.csv"), "basal_melt_rate"),
}


INJECT = os.environ.get("EQICE_TESTF_INJECT", "0") == "1"


def materialize_chained(out, N, years):
    """eqice.esm and eqice.run.json for a run of `years` years; at N < 31 the centre window of the data.
    With EQICE_TESTF_INJECT=1 the init model and the data source are dropped and the initial fields are
    written into copies of the components as defaults (for a runtime that cannot build a plan with data
    and implicit equations yet)."""
    import netCDF4
    os.makedirs(out, exist_ok=True)
    d = json.load(open(os.path.join(STAGE3, "eqice.esm")))
    d["metaparameters"]["NX"]["default"] = N
    d["metaparameters"]["NY"]["default"] = N
    for m in d["models"].values():
        if "ref" in m:
            m["ref"] = os.path.join(STAGE3, m["ref"])
    src = os.path.join(STAGE3, "data", "testf_initial.nc")
    if not os.path.exists(src):
        subprocess.run([sys.executable, os.path.join(STAGE3, "data", "make_testf_initial.py"), src], check=True)
    i0, j0 = full_window(N)
    dst = os.path.join(out, "testf_initial.nc")
    with netCDF4.Dataset(src) as a, netCDF4.Dataset(dst, "w") as b:
        b.createDimension("x", N)
        b.createDimension("y", N)
        b.createDimension("zlev", a.dimensions["zlev"].size)
        for k, v in a.variables.items():
            o = b.createVariable(k, "f8", v.dimensions)
            o.units = v.units
            o[:] = v[i0:i0 + N, j0:j0 + N, ...]
    d["data_sources"]["testf_initial"]["source"]["url_template"] = dst
    if INJECT:
        init = d["models"].pop("init")
        d.pop("data_sources")
        targets = {e["lhs"]["args"][0]: e["rhs"] for e in init["equations"]}
        inject = {}
        with netCDF4.Dataset(dst) as nc:
            for tgt, srcv in targets.items():
                comp, var = tgt.split(".")
                inject.setdefault(comp, {})[var] = np.asarray(nc[srcv][:]).tolist()
        for k, m in d["models"].items():
            doc = stage.absolute_refs(json.load(open(m["ref"])))
            for mm in doc["models"].values():
                for v, a in inject.get(k, {}).items():
                    mm["variables"][v]["default"] = a
            p = os.path.join(out, os.path.basename(m["ref"]))
            json.dump(doc, open(p, "w"))
            m["ref"] = p
    json.dump(d, open(os.path.join(out, "eqice.esm"), "w"), indent=1)
    r = json.load(open(os.path.join(STAGE3, "eqice.run.json")))
    r["time"] = {"start": 0, "duration": f"{365 * years} day"}
    json.dump(r, open(os.path.join(out, "eqice.run.json"), "w"), indent=1)


def run_chained(out, N):
    results = {}
    i0, j0 = full_window(N)
    for n in STEPS:
        d = os.path.join(out, f"chained_{n}yr")
        materialize_chained(d, N, n)
        t0 = time.time()
        p = subprocess.run(["nice", "-n", "19", os.path.join(stage.TARGET, "plan_one"), os.path.join(d, "eqice.run.json"),
                            os.path.join(d, "plan")], capture_output=True, text=True)
        if p.returncode:
            results[f"chained/{n}"] = {"planner": p.stdout[-2000:] + p.stderr[-2000:]}
            print(n, results[f"chained/{n}"], flush=True)
            continue
        model = [] if INJECT else ["--model", os.path.join(d, "eqice.esm")]
        r = subprocess.run(["nice", "-n", "19", os.path.join(stage.TARGET, "run_plan")] + model +
                           [os.path.join(d, "plan")] + list(CHAINED), capture_output=True, text=True)
        open(os.path.join(d, "run.log"), "w").write(r.stdout + r.stderr)
        res = {"returncode": r.returncode, "seconds": round(time.time() - t0, 2)}
        if r.returncode == 0:
            got = parse(r.stdout, N)
            for var, (src, field) in CHAINED.items():
                if src[0] == "csv":
                    ref = dumps.read_columns(src[1], n, src[2])[field]
                else:
                    ref = dumps.read_netcdf(src[1].format(n=n), field)
                ref = stage.window(ref, i0, j0, N)
                err = np.abs(got[var] - ref).max()
                scale = np.abs(ref).max()
                rel = float(err / scale) if scale else float(err)
                res[var] = {"max_abs": float(err), "rel": rel, "tol": TOL.get(var), "pass": rel <= TOL.get(var, 0.0)}
        else:
            res["error"] = r.stderr[-3000:]
        results[f"chained/{n}"] = res
        print(n, json.dumps(res), flush=True)
    return results


if __name__ == "__main__":
    mode, out = sys.argv[1], sys.argv[2]
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 31
    os.makedirs(out, exist_ok=True)
    report = {"N": N, "target": stage.TARGET}
    if mode in ("stages", "all"):
        report["stages"] = run_stages(out, N)
        report["calving"] = check_calving(out, N)
    if mode == "ready":
        report["stages"] = run_stages(out, N, READY)
        report["calving"] = check_calving(out, N)
    if mode in ("chained", "all"):
        report["chained"] = run_chained(out, N)
    json.dump(report, open(os.path.join(out, "report.json"), "w"), indent=1)
    print("wrote", os.path.join(out, "report.json"))
