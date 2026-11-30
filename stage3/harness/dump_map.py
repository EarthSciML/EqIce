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
