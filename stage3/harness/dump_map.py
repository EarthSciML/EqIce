"""The dump-variable -> model-variable table of ../DUMP_MAP.md, as data the stage drivers use.

Each entry: (source, field) -> model variable. A source is ("csv", component[, path]) or
("nc", relative path); fields are read in SI by dumps.py. Step-n files hold step n's values."""

def nc(path): return ("nc", path)
def cs(component, path=None): return ("csv", component, path)

SB = "stress_balance/inputs_step{n}.nc"
EN = "energy/inputs_step{n}.nc"

# Inputs of the SSA solve of step n (pre-step state and stored fields)
SSA_INPUTS = {
    "ssa.H": (cs("stress_balance"), "H"),
    "ssa.surface": (cs("stress_balance"), "surface"),
    "ssa.mask_geom": (cs("stress_balance"), "mask"),
    "ssa.topg": (cs("stress_balance"), "bed"),
    "ssa.tauc": (cs("stress_balance"), "tauc"),
    "ssa.E": (nc(EN), "enthalpy_in"),
}
# The Picard warm start: PISM keeps the previous step's (extrapolated) SSA velocity, 0 before step 1.
# EarthSciIntegrator b9dc46a..5dd2ba2's Rust planner refuses the SSA operator when the stage's state sits
# at that velocity (its central-difference check of the band model misses at the 1e-3 level), so the warm
# start is opt-in: EQICE_SSA_WARM_START=1.
import os as _os
if _os.environ.get("EQICE_SSA_WARM_START", "0") == "1":
    SSA_INPUTS["ssa.u"] = (("csv_prev", "stress_balance", None), "u")
    SSA_INPUTS["ssa.v"] = (("csv_prev", "stress_balance", None), "v")
SSA_OUTPUTS = {
    "ssa.u_pp": (cs("stress_balance"), "u"),
    "ssa.v_pp": (cs("stress_balance"), "v"),
    "ssa.taud_x": (cs("stress_balance"), "taud_x"),
    "ssa.taud_y": (cs("stress_balance"), "taud_y"),
    "ssa.hardness_x": (cs("stress_balance"), "hardness_x"),
    "ssa.hardness_y": (cs("stress_balance"), "hardness_y"),
    "ssa.F_b": (cs("stress_balance"), "F_b"),
}
# Inputs of the flow step of step n: the pre-step thickness and the stress-balance fields stored
# after the solve (the SIA flux is recomputed from H, surface, mask and the pre-step enthalpy).
FLOW_INPUTS = {
    "geometry.H": (cs("geometry"), "H_in"),
    "geometry.topg": (cs("stress_balance"), "bed"),
    "geometry.u_adv": (cs("stress_balance"), "u"),
    "geometry.v_adv": (cs("stress_balance"), "v"),
    "sia.E": (nc(EN), "enthalpy_in"),
}
FLOW_OUTPUTS = {"geometry.H": (cs("geometry"), "H_flow")}
# Inputs of the source step of step n: the thickness after front retreat, the surface mass balance,
# the combined basal melt rate stored at the start of the step.
SOURCE_INPUTS = {
    "sources.H": (cs("geometry"), "H_calving"),
    "sources.smb": (cs("surface_ocean"), "smb"),
    "sources.bmelt": (cs("stress_balance"), "bmelt"),
}
SOURCE_OUTPUTS = {"sources.H": (cs("geometry"), "H_out")}

# Inputs of the energy and age step of step n (the stress-balance fields the C++ energy step received)
ENERGY_INPUTS = {
    "energy.E": (nc(EN), "enthalpy_in"),
    "energy.H": (nc(EN), "thk"),
    "energy.mask": (nc(EN), "mask"),
    "energy.u3": (nc(EN), "uvel"), "energy.v3": (nc(EN), "vvel"), "energy.w3": (nc(EN), "wvel_rel"),
    "energy.sigma": (nc(EN), "strain_heating"),
    "energy.F_b": (nc(EN), "bfrict"),
    "energy.q_geo": (nc(EN), "heat_flux_from_bedrock"),
    "energy.T_surface": (nc(EN), "ice_surface_temp"),
    "energy.W_till": (cs("basal_strength"), "W_till"),
    "age.age": (nc("age/inputs_step{n}.nc"), "age_in"),
    "age.H": (nc("age/inputs_step{n}.nc"), "thk"),
    "age.u3": (nc("age/inputs_step{n}.nc"), "uvel"), "age.v3": (nc("age/inputs_step{n}.nc"), "vvel"),
    "age.w3": (nc("age/inputs_step{n}.nc"), "wvel_rel"),
}
ENERGY_OUTPUTS = {
    "energy.E": (nc(EN), "enthalpy"),
    "age.age": (nc("age/inputs_step{n}.nc"), "age"),
    "energy.bmelt": (cs("energy", "energy/basal_melt_rate.csv"), "basal_melt_rate"),
}
# Inputs of the hydrology update of step n
HYDROLOGY_INPUTS = {
    "hydrology.W": (cs("hydrology"), "W_in"),
    "hydrology.W_till": (cs("hydrology"), "W_till_in"),
    "hydrology.H": (cs("geometry"), "H_out"),
    "hydrology.mask": (cs("geometry"), "mask"),
    "hydrology.bmelt": (cs("stress_balance"), "bmelt"),
}
HYDROLOGY_OUTPUTS = {
    "hydrology.W": (cs("hydrology"), "W_out"),
    "hydrology.W_till": (cs("hydrology"), "W_till_out"),
}

# Inputs of the bed update of step n (the load accumulated over the 1-year interval from the step's H_out)
BED_INPUTS = {
    "bed.topg": (cs("bed"), "topg_in"),
    "bed.load_last": (cs("bed"), "load_last"),
    "bed.H": (cs("geometry"), "H_out"),
}
BED_OUTPUTS = {
    "bed.topg": (cs("bed"), "topg_out"),
    "bed.load_last": (cs("bed"), "load"),
}
