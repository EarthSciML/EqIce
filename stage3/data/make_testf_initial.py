"""Write testf_initial.nc, the Test F initial state eqice.esm's data-fed parameters read
(QUESTIONS.md Q7), from the C++ run's step-1 inputs (stage1/dumps/fullmodel; see ../DUMP_MAP.md).

The file is generated, not committed (it is gitignored, like the dumps). Fields are written on the
dimensions x, y (and zlev), x first, in SI:
  H0         pre-step-1 ice thickness             stress_balance/columns.csv H
  topg0      bed elevation                        stress_balance/columns.csv bed
  tauc0      yield stress the step-1 SSA reads     stress_balance/columns.csv tauc
  load_last0 load of the last bed update          bed/columns.csv load_last
  E0         enthalpy                             energy/inputs_step1.nc enthalpy_in
  age0       age (0)                              age/inputs_step1.nc age_in
  W0, W_till0, bmelt0 (0 at the start of Test F) hydrology/columns.csv W_in, W_till_in; stress_balance bmelt

usage: python3 make_testf_initial.py [output path]   (EQICE_FULLMODEL_DUMPS overrides the dump directory)
"""
import os
import sys

import netCDF4
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "harness"))
import dumps  # noqa: E402

out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "testf_initial.nc")
sb = dumps.read_columns("stress_balance", 1)
bed = dumps.read_columns("bed", 1)
hy = dumps.read_columns("hydrology", 1)
fields2 = {"H0": sb["H"], "topg0": sb["bed"], "tauc0": sb["tauc"], "load_last0": bed["load_last"],
           "W0": hy["W_in"], "W_till0": hy["W_till_in"], "bmelt0": sb["bmelt"]}
fields3 = {"E0": dumps.read_netcdf("energy/inputs_step1.nc", "enthalpy_in"),
           "age0": dumps.read_netcdf("age/inputs_step1.nc", "age_in")}
units = {"H0": "m", "topg0": "m", "tauc0": "Pa", "load_last0": "m", "W0": "m", "W_till0": "m", "bmelt0": "m/s",
         "E0": "J/kg", "age0": "s"}
nx, ny = sb["H"].shape
# write under a job-specific name and rename, so concurrent Test F jobs never share a half-written file
tmp = f"{out}.{os.getpid()}.tmp"
with netCDF4.Dataset(tmp, "w", format="NETCDF4") as d:
    d.createDimension("x", nx)
    d.createDimension("y", ny)
    d.createDimension("zlev", fields3["E0"].shape[2])
    d.description = "Test F initial state for stage3/eqice.esm, from stage1/dumps/fullmodel step-1 inputs (make_testf_initial.py)"
    for k, a in fields2.items():
        v = d.createVariable(k, "f8", ("x", "y"))
        v.units = units[k]
        v[:] = a
    for k, a in fields3.items():
        v = d.createVariable(k, "f8", ("x", "y", "zlev"))
        v.units = units[k]
        v[:] = a
os.replace(tmp, out)
print("wrote", out)
