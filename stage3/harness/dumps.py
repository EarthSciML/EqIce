"""Readers for the Test F full-model dumps (stage1/dumps/fullmodel), returning SI fields indexed
like the model: 2-D fields as numpy arrays [x, y] (esm cell (i+1, j+1) = C++ cell (i, j)), 3-D
fields as [x, y, zlev]. See ../DUMP_MAP.md for what each field is."""
import csv
import os

import numpy as np

DUMPS = os.environ.get(
    "EQICE_FULLMODEL_DUMPS",
    os.path.join(os.path.dirname(__file__), "..", "..", "stage1", "dumps", "fullmodel"))

# udunits' year (the Julian year, bugs.md #8): PISM writes m/year fields with it.
SECONDS_PER_YEAR = 31556925.9747

# NetCDF fields written in PISM's output units, and the factor to SI.
NC_TO_SI = {"uvel": 1.0 / SECONDS_PER_YEAR, "vvel": 1.0 / SECONDS_PER_YEAR, "wvel_rel": 1.0 / SECONDS_PER_YEAR,
            "bfrict": 1e-3, "heat_flux_from_bedrock": 1e-3}


def read_columns(component, step, path=None):
    """Per-cell CSV of a component (component/columns.csv, or path relative to the dumps) at one step.
    Returns {column: array}: 2-D [x, y] for per-cell files, 3-D [x, y, zlev] when the file has a level
    column k."""
    path = os.path.join(DUMPS, path or os.path.join(component, "columns.csv"))
    header, rows = None, []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                if line.startswith("# columns"):
                    header = line.split("=", 1)[1].strip().split(",")
                continue
            r = line.rstrip("\n").split(",")
            if int(r[0]) == step:
                rows.append(r)
    if not rows:
        raise KeyError(f"{path}: no rows for step {step}")
    ii = np.array([int(r[header.index("i")]) for r in rows])
    jj = np.array([int(r[header.index("j")]) for r in rows])
    nx, ny = ii.max() + 1, jj.max() + 1
    has_k = "k" in header
    kk = np.array([int(r[header.index("k")]) for r in rows]) if has_k else None
    shape = (nx, ny, kk.max() + 1) if has_k else (nx, ny)
    out = {}
    for c, name in enumerate(header):
        if name in ("step", "i", "j", "k"):
            continue
        try:
            vals = np.array([float(r[c]) for r in rows])
        except ValueError:
            continue
        a = np.full(shape, np.nan)
        if has_k:
            a[ii, jj, kk] = vals
        else:
            a[ii, jj] = vals
        out[name] = a
    return out


def read_netcdf(relpath, var):
    """One field of a dump NetCDF file in SI, transposed to [x, y(, zlev)]."""
    import netCDF4
    with netCDF4.Dataset(os.path.join(DUMPS, relpath)) as d:
        v = np.asarray(d[var][0], dtype=float)  # drop time
    v = np.swapaxes(v, 0, 1)                    # (y, x, ...) -> (x, y, ...)
    return v * NC_TO_SI.get(var, 1.0)


def steps():
    """steps.csv as a list of dicts."""
    out = []
    with open(os.path.join(DUMPS, "steps.csv")) as f:
        lines = [l for l in f if not l.startswith("#")]
    hdr = "step,t_seconds,t_365day_years,dt_seconds,dt_reason,ice_volume_m3,max_H_m,max_speed_m_per_s,max_tauc_Pa,max_bmelt_m_per_s,max_age_s,max_w_m_per_s,calving_volume_change_m3,frontal_melt_volume_change_m3,bed_max_change_m,total_water_m3".split(",")
    for r in csv.reader(lines):
        out.append(dict(zip(hdr, r)))
    return out
