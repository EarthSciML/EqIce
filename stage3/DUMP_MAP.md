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
| `energy/inputs_stepN.nc` `enthalpy_in` | `ssa.E`, `sia.E` (later `energy.E`) | input (pre-step enthalpy) |
| `picard/columns.csv` `k`, `rel_change` | the solve record of node `ssa_solve` | iteration count and last relative change (QUESTIONS.md Q8: PISM's norm differs) |
| `picard/step1_iterNN.nc` `ussa_velocity`, `nuH_x`, `nuH_y` | `ssa.u`, `ssa.nuH` per Picard iterate | step 1 only |

The SSA's own cell type (`ssa.mask`, threshold 10 m) is not dumped.

## Basal strength (`basal_strength/columns.csv`; driver stage 4)

| Dump field | Model variable | Role |
|---|---|---|
| `H` | `geometry.H` | input (pre-step) |
| `W_till` | `yield_stress.W_till` (later `hydrology.W_till`) | input (previous step's hydrology) |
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

## Energy, age, hydrology, calving (components not written yet)

| Dump | Planned model variable |
|---|---|
| `energy/inputs_stepN.nc` `enthalpy_in`, `enthalpy`; CSV `E_in`, `E_out` | `energy.E` before and after the energy leaf and `energy_post` |
| `energy` `uvel`, `vvel`, `wvel_rel`, `strain_heating`; CSV `u3`, `v3`, `w3`, `sigma` | `sb.u3`, `sb.v3`, `sb.w3`, `sb.sigma` (stored stress-balance fields) |
| `energy` `heat_flux_from_bedrock`, `bedtoptemp`; CSV `basal_heat_flux`, `bedtoptemp` | `energy.G_basal`, `energy.T_bedtop` (BTU_Minimal) |
| `energy` `ice_surface_temp` | `surface.T_surface` |
| `energy/basal_melt_rate.csv` `basal_melt_rate` | `energy.bmelt` (the next step's `sources.bmelt_grounded`) |
| `age/inputs_stepN.nc` `age_in`, `age`; CSV `age_in`, `age_out` | `age.age` before and after the age leaf |
| `hydrology/columns.csv` `W_till_in/out`, `W_in/out`, `overburden`, `flux_u/v`, `sliding_speed` | `hydrology.W_till`, `hydrology.W`, `hydrology.P_overburden`, `hydrology.Q_x/y`, `sb.u_adv`/`v_adv` speed |
| `calving/columns.csv` (all rates 0 on Test F) | `calving.*` rates, `front_retreat` map |

## Steps (`steps.csv`)

`dt_seconds` and `dt_reason` are the macro step and its reason (the integrator records both;
bugs.md #11 makes PISM's reason a tie-break among equal limits). `ice_volume_m3`, `max_H_m`, … are
diagnostics the harness recomputes from the fields.
