# Test F dumps → stage-3 model names

The C++ reference run is `stage1/instrument/instrument_icemodel.cc` (`stage1/runs/fullmodel.json`):
Test F, 31 × 31 × 61, 5 steps of `dt` = 31 536 000 s. Its dumps are in `stage1/dumps/fullmodel/`
(gitignored). This table names, for every dumped field, the model variable of `eqice.esm` it
corresponds to (qualified by the mount name in `eqice.esm`), and when in `IceModel::step` the C++ code
wrote it. `stage3/harness/dump_map.py` holds the same table as data; this file is its description.

## Conventions

- **Indices.** A CSV row's `(i, j)` is 0-based C++; the model cell is `(i + 1, j + 1)`, `x` first.
  NetCDF fields are `(time, y, x)` or `(time, y, x, z)`; the harness transposes to `(x, y[, zlev])`.
  Level `k` (0-based) is `zlev` index `k + 1`, height `k · 4000/60` m.
- **Units.** CSV columns are SI. NetCDF fields are in PISM's *output* units where the variable has
  `units` and an output unit: `uvel`, `vvel`, `wvel_rel` in m/year with udunits' Julian year
  (1 year = 31 556 925.9747 s, bugs.md #8), `bfrict` and `heat_flux_from_bedrock` in mW/m²; everything
  else SI. The harness converts to SI; it prefers the CSV where both exist.
- **Step boundaries.** "pre-step" is the state at the start of `IceModel::step` (stage 1 of the driver);
  each stage's inputs are the outputs of the stage before it in the same step.

## Stress balance (`stress_balance/columns.csv`, `inputs_stepN.nc`; driver stage 2)

| Dump field (CSV / NetCDF) | Model variable | Role |
|---|---|---|
| `H` / `thk_sb` | `geometry.H` | input (pre-step state) |
| `surface` / `usurf_sb` | `geometry.surface` | observed, check |
| `bed` / `topg_sb` | `bed.topg` | input (stored parameter) |
| `mask` / `mask_sb` | `geometry.mask` | observed, check (threshold 0.01 m) |
| `tauc` / `tauc_sb` | `yield_stress.tauc` | input (stored by the previous step's `yield_stress` map) |
| `u`, `v` / `u_ssa`, `v_ssa` | `ssa.u_pp`, `ssa.v_pp` (then `sb.u_adv`, `sb.v_adv`) | output of the SSA solve (after extrapolation) |
| `speed` | `ssa.speed` | output |
| `F_b` / `bfrict` (mW/m²) | `ssa.F_b` (then `sb.F_b`) | output |
| `taud_x`, `taud_y` / `utaud`, `vtaud` | `ssa.taud_x`, `ssa.taud_y` | output (state-only) |
| `nuH_x`, `nuH_y` / `nuH[0]`, `nuH[1]` | `ssa.nuH[:, :, 1]`, `ssa.nuH[:, :, 2]` | output (at the converged velocity) |
| `hardness_x`, `hardness_y` / `ice_hardness[0]`, `[1]` | `ssa.hardness_x`, `ssa.hardness_y` | output (state-only) |
| `bmelt` / `bmelt_sb` | `sources.bmelt` | input (stored by the `basal_melt` map at the start of the step) |
| `water_column_pressure` / `wcp_sb` | — | not modelled (ocean water column pressure; CFBC is off) |
| `energy/inputs_stepN.nc` `enthalpy_in` | `energy.E` (read by `ssa.E`, `sia.E`) | input (pre-step enthalpy) |
| `picard/columns.csv` `k`, `rel_change` | the solve record of node `ssa_solve` | iteration count and last relative change (QUESTIONS.md Q8: PISM's norm differs) |
| `picard/step1_iterNN.nc` `ussa_velocity`, `nuH_x`, `nuH_y` | `ssa.u`, `ssa.nuH` per Picard iterate | step 1 only |

The SSA's own cell type (`ssa.mask`, threshold 10 m) is not dumped.

## Basal strength (`basal_strength/columns.csv`; driver stage 4)

| Dump field | Model variable | Role |
|---|---|---|
| `H` | `geometry.H` | input (pre-step) |
| `W_till` | `hydrology.W_till` (read by `yield_stress.W_till`) | input (previous step's hydrology) |
| `phi` (degrees) | `yield_stress.phi_deg` | input (30 everywhere) |
| `N_till` | `yield_stress.N_till` | output |
| `tauc` | `yield_stress.tauc_new` → `yield_stress.tauc` | output of the `yield_stress` map |

## Geometry (`geometry/columns.csv`; driver stages 7, 8, 11)

| Dump field | Model variable | Role |
|---|---|---|
| `H_in` | `geometry.H` | input of the flow leaf |
| `dH_flow` | `geometry.dH_flow` | output (flow increment) |
| `flux_divergence` | `geometry.div_Q` | output |
| `H_flow` | `geometry.H` after the `flow` leaf and `enforce_consistency` | output |
| `H_calving` | `geometry.H` after `front_retreat` | output (front retreat not modelled; equals `H_flow` on Test F) |
| `tsmb`, `bsmb` | `sources.dH_SMB`, `sources.dH_BMB` | output (effective SMB and BMB thickness changes) |
| `H_out` | `geometry.H` after the `source` leaf and `enforce_consistency_after_source` | output |
| `Href` | `geometry.Href` | output (0 on Test F) |
| `mask` | `geometry.mask` | output (final) |
| `conservation_error` | — | PISM bookkeeping, not modelled |
| `dH_calving`, `dH_frontal_melt` | — | front retreat, not modelled (0 on Test F) |

## Surface and ocean (`surface_ocean/columns.csv`; driver stages 9, 10)

| Dump field | Model variable | Role |
|---|---|---|
| `smb` (kg m⁻² s⁻¹) | `surface.smb` | observed, check (inline test, 12/12) |
| `surface_temp` | `surface.T_surface` | observed, check |
| `shelf_base_temp` | `ocean.shelf_base_temperature` | observed, check |
| `shelf_base_mass_flux` | `ocean.shelf_base_mass_flux` | observed, check |
| `sea_level` | `*.sea_level` (parameters, 0) | constant |
| `accumulation`, `melt`, `runoff`, `water_column_pressure` | — | dummies of the Test F surface; not modelled |

## Bed (`bed/columns.csv`; driver stage 13)

| Dump field | Model variable | Role |
|---|---|---|
| `topg_in` | `bed.topg` before the `bed_deformation` map | input |
| `load` | `bed.load_avg` | output (time-averaged load of the interval) |
| `load_last` | `bed.load_last` before the map | input |
| `topg_out` | `bed.topg_new` → `bed.topg` | output of the map |
| `uplift` (m/s) | `bed.uplift_new` → `bed.uplift` | output |

## Energy and age (`energy/inputs_stepN.nc`, `columns.csv`, `basal_melt_rate.csv`; `age/…`; driver stages 5, 6)

| Dump field (NetCDF / CSV) | Model variable | Role |
|---|---|---|
| `enthalpy_in` / `E_in` | `energy.E` before `energy_boundary` | input (pre-step state) |
| `enthalpy` / `E_out` | `energy.E` after `energy_post` | output |
| `uvel`, `vvel`, `wvel_rel` (m/year) / `u3`, `v3`, `w3` | `sia.u3`, `sia.v3`, `sia.w3` → `sb.u3`, `sb.v3`, `sb.w3` | stress-balance output, energy and age input |
| `strain_heating` / `sigma` | `sia.strain_heating` → `sb.sigma` | the same |
| `bfrict` (mW/m²) / `F_b` | `ssa.F_b` → `sb.F_b` | the same |
| `heat_flux_from_bedrock` (mW/m²) / `basal_heat_flux` | `energy.q_geo` | input (BTU_Minimal: the geothermal flux, 0.042 W/m²) |
| `ice_surface_temp` / `surface_temp` | `surface.T_surface` | input |
| `thk`, `mask`, `usurf`, `topg` | `geometry.H`, `geometry.mask`, `geometry.surface`, `bed.topg` | input (pre-step) |
| `bedtoptemp` | — | BTU_Minimal's bedrock-top temperature, not modelled (its flux is the geothermal flux) |
| `basal_melt_rate.csv` `basal_melt_rate` | `energy.bmelt_new` → `energy.bmelt` | output (grounded rate; the next step's `sources.bmelt_grounded`) |
| `age/inputs_stepN.nc` `age_in`, `age`; CSV `age_in`, `age_out` | `age.age` before `energy_boundary` and after the energy/age leaf | input, output |

The C++ solves each column on a 62-level fine grid and interpolates (bugs.md #12); the model keeps the 61
storage levels as its states and runs each step on the same fine levels through `energy.E_f` and
`age.age_f` (the `energy_boundary` and `energy_post` maps interpolate), so energy and age match to round-off.

## Hydrology (`hydrology/columns.csv`; driver stage 12)

| Dump field | Model variable | Role |
|---|---|---|
| `W_in`, `W_out` | `hydrology.W` before and after the hydrology subcycle | input, output |
| `W_till_in`, `W_till_out` | `hydrology.W_till` before and after | input, output |
| `overburden` | `hydrology.R` (= overburden on the flat Test F bed) | check |
| `flux_u`, `flux_v` | — | the step-averaged flux, a diagnostic, not modelled |
| `sliding_speed` | `ssa.speed` | not used by Routing |

## Calving (`calving/columns.csv`; driver stage 8)

| Dump field | Model variable | Role |
|---|---|---|
| `H` (after front retreat), `mask` | `calving.H_calved` → `geometry.H` after `front_retreat` | output (equals `H_flow` on Test F) |
| `removed_float_kill`, `removed_thickness` | `H - calving.H_fk`, `calving.H_fk - calving.H_calved` | 0 on Test F |
| `eigen1`, `eigen2`, `vonmises_*`, `*_rate`, `retreat_rate`, `removed_rates`, `open_ocean` | — | calving rates and front retreat, deferred (QUESTIONS.md Q6); 0 on Test F |

## Initial state (`data/testf_initial.nc`, from `data/make_testf_initial.py`)

`init.H0`, `init.topg0`, `init.tauc0`, `init.load_last0`, `init.E0`, `init.age0`, `init.W0`, `init.W_till0`
are the step-1 inputs above (`H`, `bed`, `tauc` of the stress balance, `load_last` of the bed, `enthalpy_in`,
`age_in`, `W_in`, `W_till_in`); `ic` equations in `eqice.esm` give them to the states.

## Steps (`steps.csv`)

`dt_seconds` and `dt_reason` are the macro step and its reason (the integrator records both;
bugs.md #11 makes PISM's reason a tie-break among equal limits). `ice_volume_m3`, `max_H_m`, … are
diagnostics the harness recomputes from the fields.
