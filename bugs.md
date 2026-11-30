# Bugs and issues found in the PISM C++ codes

Centralized list per PLAN.md §8. Each entry records: location, description,
impact, whether the `.esm` reproduces or corrects it, and status.

## 1. PISM 2.3.2 configure hard-fails when UDUNITS-2 is absent

- **Location:** `CMake/FindUDUNITS2.cmake` (lines 63–86), triggered from
  `CMake/PISM_CMake_macros.cmake` line 157.
- **Description:** `pism_find_prerequisites` calls `find_package(UDUNITS2)`
  without `REQUIRED`, but the Find module itself runs a compile+run probe and,
  when the probe fails (no udunits2), falls through to
  `find_package(EXPAT REQUIRED)`. On a system with neither udunits2 nor
  expat development files, configure aborts with
  `Could NOT find EXPAT (missing: EXPAT_LIBRARY EXPAT_INCLUDE_DIR)`.
  UDUNITS-2 is effectively a **required** dependency to build PISM: the
  bundled `src/external/calcalcs/utCalendar2_cal.c` unconditionally includes
  `udunits2.h` and links `libudunits2` (calendar conversions used by the time
  module). The CMake code, however, treats it as optional, so the failure mode
  is confusing.
- **Impact on results:** none (build-time issue only).
- **Workaround / patch applied locally** (`stage1/pism/CMake/FindUDUNITS2.cmake`):
  `find_package(EXPAT QUIET)`; if EXPAT is unavailable, report
  "building PISM without UDUNITS-2 support" and set `UDUNITS2_FOUND FALSE`
  with empty include/library variables. (With no udunits2 at all the build
  still fails later in `calcalcs`; we built udunits2 from source —
  see `stage1/build/build-local-deps.sh`.)
- **Reproduced/corrected in .esm:** n/a (build tooling).
- **Status:** patched locally; candidate upstream bug report.

## 2. PISM_CONFIG_FILE default points at /usr/local when installed to a custom prefix

- **Location:** `CMakeLists.txt` lines 64–66
  (`set (Pism_CONFIG_FILE "${CMAKE_INSTALL_FULL_DATADIR}/pism/pism_config.nc")`).
- **Description:** when building with a non-default `CMAKE_INSTALL_PREFIX`,
  the compiled-in default config path is still derived from the install prefix
  *at configure time*; there is no environment-variable override (e.g.
  `PISM_PREFIX` only affects shell scripts in examples). Running the binary
  from the build tree without installing fails with
  `PISM ERROR: No such file or directory ... pism_config.nc`. This is standard
  CMake behavior (not strictly a bug), but it is a footgun for stage-1
  instrumentation runs from the build tree.
- **Impact on results:** none; resolved by `make install` to
  `stage1/build/install` (see `stage1/build/build-pism.sh`).
- **Status:** documented; no code change needed.

## 3. PISM 2.3.2 full-model verification test V aborts with "too many low temps"

- **Location:** `src/icemodel/IceModel.cc` (step ordering: `energy_step` at
  line 491 runs before `m_ocean->update` at line 569);
  `src/coupler/ocean/Constant.cc` (`init_impl` does not compute
  `shelf_base_temperature`); `src/verification/iceCompModel.cc`
  (`allocate_energy_model` unconditionally creates `TemperatureModel_Verification`).
- **Description:** `pism -test V ...` (the full-model SSA verification test)
  aborts at the first time step with `PISM ERROR: too many low temps: 18`.
  Root cause chain:
  1. Verification mode always uses `ocean::Constant` and the temperature-based
     energy model (`IceCompModel::allocate_energy_model` ignores `energy.model`).
  2. `ocean::Constant::init_impl` computes only the water-column pressure;
     `shelf_base_temperature` is computed only in `update_impl`.
  3. In `IceModel::step`, `energy_step` runs **before** `m_ocean->update`, so at
     the first step the energy model sees `shelf_base_temp = 0` K.
  4. Floating cells (the upstream 600 m columns of test V) get a 0 K basal
     Dirichlet BC → the column solve produces ~0–151 K near the base → the
     temperature model's hard low-temperature check (`T < 200 K`, count > 10)
     aborts the run.
  Instrumented debug output at the first step (column i=0, j=0, H=600 m,
  mask=3): `T_shelf=0.000`, solution `x = [0.00, 151.26, 221.51, ...]`.
- **Impact on results:** test V cannot be run as documented in the PISM manual
  for v2.3.2. The dedicated SSA executables (`pism_ssa_test_cfbc`, used by
  PISM's own CI) are unaffected — they do not use the energy model. The same
  0 K shelf-base glitch affects the *first* energy step of any run with
  floating ice and the default `constant` ocean model, but the enthalpy model
  has no hard low-temperature abort, so normal runs recover after one step.
- **Reproduced/corrected in .esm:** n/a (C++ runtime issue). The `.esm`
  ocean-coupling component should compute `shelf_base_temperature` at
  initialization, not rely on a first update.
- **Status:** documented; workaround for Stage 1 is to instrument the SSA
  boundary via `pism_ssa_test_*` (see `stage1/runs/README.md`). Candidate
  upstream fix: compute `shelf_base_temperature` in `Constant::init_impl`, or
  move `m_ocean->update` before `energy_step` in `IceModel::step`.

## 5. ConstantPIK.cc sign comment contradicts the code: shelf_base_mass_flux is positive for melting

- **Location:** `src/coupler/ocean/ConstantPIK.cc` lines 136–137
  (`PIK::mass_flux`, the Beckmann–Goosse sub-shelf parameterization).
- **Description:** the comment claims "shelfbmassflux is positive if ice is
  freezing on; here it is always negative" and "same sign as ocean_heat_flux
  (positive if massflux FROM ice TO ocean)". Both claims are wrong for the
  code that follows: `result = ocean_heat_flux / L`, with
  `ocean_heat_flux = melt_factor * rho_w * c_p * gamma_T * (T_ocean - T_f)`
  and `T_f = 273.15 + 0.0939 - 0.057*S + 7.64e-4*z_b` (`z_b = -(rho_i/rho_w) H
  <= 0`). With the default `T_ocean = -1.7 C` the flux is **positive
  everywhere** (`T_ocean - T_f > 0`), and the downstream consumers
  (`IceModel::combine_basal_melt_rate` → `GeometryEvolution` with
  `dH_BMB = -dt*mf/rho_i`) interpret a positive shelf-base mass flux as
  **melting** (thickness loss). So the sign convention is "positive =
  melting", the flux is never negative under the shelf, and the comment is
  wrong on both points.
- **Impact on results:** none (comment only) — but it is a trap for a
  reimplementation: an `.esm` ocean-coupling component must reproduce
  `mf = Q/L` positive = melting, not the comment's "always negative /
  positive = freezing". The Stage-1 surface/ocean dumps record the actual
  sign.
- **Reproduced/corrected in .esm:** the surface/ocean Stage-1 traces record
  `shelf_base_mass_flux > 0` (melting) under the shelf; the Stage-2
  ocean-coupling component will reproduce the code (positive = melting).
- **Status:** documented; candidate upstream comment fix.

## 6. instrument_sia.cc dumps a `flow` column inconsistent with the authoritative delta/D chain at temperate columns

- **Location:** `stage1/instrument/instrument_sia.cc` (~line 225 and 505–523):
  the delta.csv `flow` column is computed with a **Cold** `EnthalpyConverter`
  (`T_melting` set to ~1e6 K) instead of the model's standard converter.
- **Description:** the SIA diffusivity chain `delta = e*theta*2*p*flow` depends
  on the flow-law strain factor, which uses `T = EnthalpyConverter::temperature(E,p)`.
  For a temperate column the standard converter returns the pressure melting
  point `T_m(p) ≈ 271 K`, while the Cold converter returns ~1e6 K, giving a
  materially different `flow` (and hence different `delta`) at temperate levels.
  Concretely at the dome column (15,15,0), level k=0: the dumped `flow` is
  `6.9503589963157444e-16` Pa⁻¹ s⁻¹ but the value consistent with the dumped
  `delta` (and with the standard converter) is `6.0692719227331421e-16`
  Pa⁻¹ s⁻¹ — a ~14.5% error. The dumped `delta` and `D` columns are
  **authoritative** (they come from the SIAFD computation proper, whose flow
  uses the standard converter): `2*p*flow_true == delta` to full precision, while
  `2*p*flow_dump != delta`. Only temperate columns are affected; cold columns
  (e.g. (20,15,0), (10,3,0)) dump a `flow` that matches the true value.
- **Impact on results:** the `.esm` SIA diffusivity component reproduces the
  *authoritative* chain (delta → I → D) using the standard `enthalpy_to_temperature`
  template; its `flow` unknown matches the dumped delta column, not the buggy
  dumped flow column. No `.esm` test asserts the buggy flow column.
- **Reproduced/corrected in .esm:** corrected — `stage2/sia.esm`
  `SIADiffusivityColumn.flow` uses the standard enthalpy converter
  (`ice_rheology_templates.esm` `enthalpy_to_temperature`); tests assert
  `delta`, `I`, `D`, `stress`, `pressure`, `T`.
- **Status:** documented; candidate fix: replace the Cold converter in
  `instrument_sia.cc` with the standard converter when dumping `flow`.

## 4. StressBalance::Inputs::dump() aborts: writes an undefined config variable

- **Location:** `src/stressbalance/StressBalance.cc`
  (`Inputs::dump(const char *filename)`), calls
  `io::write_config(*config, "pism_config", output)`.
- **Description:** `Inputs::dump()` is dead code in v2.3.2 (never called by the
  model). It creates an output file with `SynchronousOutputWriter` but never
  `define_variable`s the `pism_config` variable before `write_config()` calls
  `file.write_text("pism_config", ...)`. Running it aborts with
  `PISM ERROR: NetCDF: Variable not found while writing variable 'pism_config'`.
  This is the natural input-dump hook for Stage-1 instrumentation of the
  stress-balance boundary.
- **Impact on results:** none for model runs (dead code); a Stage-1
  workaround was needed — the SIA driver (`stage1/instrument/instrument_sia.cc`)
  writes the input+output NetCDF directly with the same writer/define/write
  pattern instead of calling `Inputs::dump()`.
- **Reproduced/corrected in .esm:** n/a (C++ I/O issue).
- **Status:** documented; candidate upstream fix: `file.define_variable(...)`
  for `pism_config` before writing, or drop the `write_config` call from
  `Inputs::dump()`.

---
## 7. Config::set_number() stores values in the key's declared units, not internal units

- **Location:** `src/util/Config.cc` (`Config::set_number`), found by the
  Stage-3 full-model driver (`stage1/instrument/instrument_icemodel.cc`).
- **Description:** passing a value in the key's *internal* units to a key
  whose declared unit is e.g. `"365days"` silently stores the raw number in
  the declared units — passing SI seconds for a dt key set 31.5 **million**
  years (the first full-model run took 152-yr steps because of exactly this).
- **Impact on results:** severe if a driver/config sets such keys with SI
  values; the unit conversion must be done by the caller.
- **Reproduced/corrected in .esm:** n/a (C++ config API quirk); the .esm
  world is unit-explicit, so the hazard does not exist there.
- **Status:** documented; driver converts explicitly before `set_number`.

## 8. udunits "years" is the Julian year (365.2425 d), not the 365-day model year

- **Location:** UDUNITS-2 calendar (used by PISM's `units::convert`), found by
  the Stage-3 full-model driver.
- **Description:** `units::convert(1.0, "years", "seconds")` =
  31556925.97 s (Julian year), whereas PISM's model year / `max_timestep`
  uses 365-day years (31536000 s). PISM display messages (e.g. ConstantOcean
  "0.051914 m/year") are also Julian-year-based.
- **Impact on results:** unit-conversion discrepancies between dumps and
  expectations if the wrong year convention is used; the Stage-2 .esm
  components already use the tropical year 3.15569259747e7 s (UDUNITS) for
  basal-drag bit-exactness.
- **Reproduced/corrected in .esm:** the .esm components pin the tropical year
  explicitly (documented in PROGRESS.md); no correction needed.
- **Status:** documented; conversion convention is per-context.

## 9. PISM 2.3.2 default constants.ice.density = 910 kg/m³ (not 917)

- **Location:** `src/pism_config.cdl` (`constants.ice.density`), found by the
  Stage-3 full-model driver.
- **Description:** the v2.3.2 default ice density is 910 kg/m³; 917 appears
  only in specific test configurations.
- **Impact on results:** mass/force conversions in the full model differ from
  any .esm component that assumed 917; the stage-2 components pinned their
  values from the per-boundary dumps, but the full-model driver must use the
  default 910 (or override explicitly).
- **Reproduced/corrected in .esm:** .esm components take density as a pinned
  parameter from their dumps; no correction needed.
- **Status:** documented; the full-model run config records the value used.

## 10. PointwiseIsostasy::init_impl() never sets m_topg_last (anchors first update to 0)

- **Location:** `src/earth/PointwiseIsostasy.cc` (`init_impl`), found by the
  Stage-3 full-model driver.
- **Description:** `init_impl()` leaves `m_topg_last` at its fresh-allocation
  value (0); only `bootstrap_impl()` sets it. A cold start with a nonzero
  initial bed would have its first update anchored to `topg_last = 0`,
  discarding the initial bed. Invisible on test-F (initial bed = 0), so the
  driver could not trigger it — the anchor bug is latent.
- **Impact on results:** wrong first-step bed displacement for nonzero
  initial beds (e.g. real topographies, test V).
- **Reproduced/corrected in .esm:** n/a (not exercised by the dumps);
  the `bed_deformation.esm` component reproduces the *correct* anchoring.
- **Status:** documented; candidate upstream fix: set `m_topg_last = topg`
  at the end of `init_impl`.

## 11. max_timestep ties: dt_max seeded with time_stepping.maximum_time_step; reason is std::sort tie-breaking

- **Location:** `src/stressbalance/timestepping.cc` (2D/3D CFL), found by the
  Stage-3 full-model driver.
- **Description:** `dt_max` is seeded with `time_stepping.maximum_time_step`
  and, with near-zero velocities, all five finite restrictions tie at exactly
  31536000 s; the reported "reason" is then pure `std::sort` tie-breaking
  (e.g. "age model (overrides 2D CFL)" on the test-F run). Reproducing the
  driver's step size required replicating the full 17-entry submodel map and
  the three infinite "reporting" restrictions.
- **Impact on results:** none on physics (all restrictions equal); affects
  reproducibility of step sizes and the recorded reason string.
- **Reproduced/corrected in .esm:** the .esm orchestration takes dt from the
  dumps (`steps.csv`), so the tie-break is irrelevant there.
- **Status:** documented.

## 12. The column solves' fine grid has 62 levels on an equally spaced 61-level grid (floating-point ceil)

- **Location:** `src/util/ColumnSystem.cc` (`columnSystemCtx::init_fine_grid`, line 297), used by the
  enthalpy, temperature and age column systems; found while rewriting stage 3.
- **Description:** the fine grid's size is `ceil(Lz / dz_min) + 1` with `dz_min` the smallest storage
  spacing. On the Test F grid (Lz = 4000 m, Mz = 61, equally spaced) `Lz / dz_min` evaluates to
  60.000000000000135, so the fine grid has 62 levels of 4000/61 m instead of the storage grid's 61 of
  4000/60 m, and every column solve interpolates storage → fine → storage although the grid needs none.
- **Impact on results:** a small interpolation error in enthalpy and age every step (the stage-2 3-D
  energy work carried the fine grid as an index set `lev_f` to match the dumps).
- **Reproduced/corrected in .esm:** open (QUESTIONS.md Q1 of the stage-3 rewrite).
- **Status:** documented; candidate upstream fix: compare against a tolerance before `ceil`, or use the
  storage grid when it is equally spaced.

## 13. The time-step resolution floor truncates to multiples of 1/resolution, not of resolution

- **Location:** `src/icemodel/timestepping.cc` line 231 (`IceModel::max_timestep`), copied verbatim into
  the stage-1 full-model driver.
- **Description:** `dt = std::floor(result.dt * resolution) / resolution` with `resolution` in seconds
  floors dt to a multiple of `1/resolution` seconds. The intent (the comment and the config key's
  description: "time steps are rounded down to be a multiple of this number") is
  `floor(dt / resolution) * resolution`. The two agree only for `resolution` = 1 s, the default.
- **Impact on results:** none with the default `time_stepping.resolution` = 1 s (Test F); with another
  resolution the step is floored at the wrong granularity.
- **Reproduced/corrected in .esm:** EarthSciIntegrator's `step.resolution` floors to a multiple of the
  resolution (spec/run-config.md §5), which equals PISM at 1 s.
- **Status:** documented; candidate upstream fix: `std::floor(result.dt / resolution) * resolution`.
