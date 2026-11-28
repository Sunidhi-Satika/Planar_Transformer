"""Build the thermal hand-off release: bodies.csv, materials.csv, bc.json, operating_point.json, heat_map.png, results template."""
import json, os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REL = os.path.join(HERE, "rel_20261128_v1")
P = json.load(open(os.path.join(HERE, "..", "maxwell_q3d", "design_v2", "design_v2_params.json")))
raw = pd.read_csv(os.path.join(REL, "maxwell_object_loss_raw.csv"))
raw["ohmic_loss_W"] = pd.to_numeric(raw["ohmic_loss_W"])

A_, F_, C_, WW, WH, LG = 64.0, 50.8, 10.2, 21.8, 5.1, P["lg_mm"]
W, G, PULL, h, t, ECL = P["w_mm"], P["g_mm"], P["pull_mm"], P["h_mm"], P["t"], P["end_clear_mm"]
seq = P["seq"]; L = len(seq); PITCH = W + G
zs = []; zc = 0.0
for i in range(L):
    if i > 0:
        zc += P["d_ps_mm"] if seq[i] != seq[i - 1] else P["d_pp_mm"]
    zs.append(zc); zc += h
HS = zc; zb = (WH - HS) / 2; ztop = zb + HS
core_vol = A_ * F_ * WH * 2 + C_ * F_ * (WH - LG) + 2 * ((A_ / 2 - C_ / 2 - WW) * F_ * WH)
ylast = F_ / 2 + ECL + W / 2 + (t - 1) * PITCH
BX = A_ / 2 + 6.0; BY = ylast + W / 2 + 2.0
ring_vol, ring_z = {}, {}
for i in range(L):
    pol = "P" if seq[i] > 0 else "S"
    for r in range(t):
        X = C_ / 2 + PULL + W / 2 + r * PITCH; Y = F_ / 2 + ECL + W / 2 + r * PITCH
        vol = (2 * (X + W / 2) * 2 * (Y + W / 2) - 2 * (X - W / 2) * 2 * (Y - W / 2)) * h
        nm = "%s_L%d_R%d" % (pol, i + 1, r)
        ring_vol[nm] = vol; ring_z[nm] = (ztop - zs[i] - h, ztop - zs[i])
cu_vol = sum(ring_vol.values())
board_vol = (2 * BX * 2 * BY - (C_ + 0.8) * (F_ + 0.8) - 2 * ((A_ / 2 - C_ / 2 - WW) + 0.8) * (F_ + 0.8)) * HS - cu_vol

Ip, Is = 10.68, 10.23     # A rms at 360 V / 3.3 kW (Twin Builder / Python converter)
Ip0, Is0 = 9.51, 9.16     # A rms used in the Maxwell run
fP, fS = (Ip / Ip0) ** 2, (Is / Is0) ** 2
P_core = 6.5              # W analytic iGSE at 360 V

rows = [("Core", "ferrite_3C97", core_vol, P_core, "analytic iGSE (not simulated in Maxwell)",
         "E64/10/50 + plate; centre-leg gap %.3f mm at plate side; spread uniformly over volume" % LG)]
for _, r in raw.iterrows():
    nm = r["object"]
    if nm in ring_vol:
        f = fP if nm.startswith("P") else fS
        rows.append((nm, "copper", ring_vol[nm], r["ohmic_loss_W"] * f, "Maxwell 3D ohmic loss x (I_op/I_run)^2",
                     "z %.2f..%.2f mm" % ring_z[nm]))
rows.append(("PCB_FR4", "FR4_epoxy", board_vol, 0.0, "no heat source",
             "board with copper cut out; %.1f x %.1f mm, z %.2f..%.2f mm" % (2 * BX, 2 * BY, zb, ztop)))
df = pd.DataFrame(rows, columns=["body", "material", "volume_mm3", "heat_W", "source", "note"])
df.insert(4, "heat_W_per_m3", df["heat_W"] / (df["volume_mm3"] * 1e-9))
df.to_csv(os.path.join(REL, "bodies.csv"), index=False, float_format="%.6g")
cu = df[df.material == "copper"]
pri = cu[cu.body.str.startswith("P_")].heat_W.sum(); sec = cu[cu.body.str.startswith("S_")].heat_W.sum()
tot_cu = pri + sec
print("copper %.2f W (P %.2f, S %.2f), core %.2f, total %.2f" % (tot_cu, pri, sec, P_core, tot_cu + P_core))
print("core vol %.0f, board vol %.0f, cu vol %.0f mm3; board %.1f x %.1f mm" % (core_vol, board_vol, cu_vol, 2 * BX, 2 * BY))

mat = [
 ("copper", 390, 390, 8960, 385, "conductor", "handbook", "loss map computed with Cu at 20 C"),
 ("ferrite_3C97", 4.0, 4.0, 4800, 750, "core", "typical datasheet-class [VERIFY]", "k 3.5-5 W/mK"),
 ("FR4_epoxy", 0.30, 0.30, 1850, 1100, "board dielectric", "typical [VERIFY]", "copper is explicit so isotropic 0.3 is fine"),
 ("gap_pad_core_to_coldplate", 3.0, 3.0, 2500, 1000, "interface pad 0.75 mm", "assumption [VERIFY]", "Case A"),
 ("potting_between_pcb_and_core", 1.5, 1.5, 1800, 1000, "gap filler ~0.2 mm each side of board", "assumption [VERIFY]", "Case A0 uses air instead"),
 ("air", 0.026, 0.026, 1.1, 1005, "sealed housing air", "handbook", "natural convection h~5 W/m2K if modelled"),
 ("coolant_glycol_water", 0.4, 0.4, 1070, 3300, "cold plate fluid", "typical", "only if the plate is resolved"),
]
pd.DataFrame(mat, columns=["material", "k_inplane_W_mK", "k_through_W_mK", "density_kg_m3", "cp_J_kgK", "use", "source", "note"]).to_csv(os.path.join(REL, "materials.csv"), index=False)

bc = dict(
 coordinate_system="origin at centre of E64 footprint; x along 64 mm length, y along 50.8 mm depth, z up (plate side +z); mm",
 fixed_inputs=dict(
  geometry="E64/10/50 core, 12-layer winding and board as in assembly.step (do not change)",
  heat_W="bodies.csv (+-15 %); also run x1.15",
  coolant_inlet_temperature_C=dict(nominal=65, hot_climate=85),
  limits_C=dict(core_hotspot=110, copper=125, pcb_FR4_continuous=130),
  sealed_unit="IP67 housing: no airflow over the transformer; heat leaves by conduction into your cooling system"),
 free_to_design=[
  "where the heat leaves: core bottom, core top, board overhang, any combination",
  "cold plate type, channel layout, flow rate (liquid cooling system as a whole)",
  "interface materials and thicknesses (gap pad, potting, gap filler), plate material",
  "extra heat paths: copper/aluminium wedges, clamps, thermal vias, heat spreaders"],
 starting_point_not_a_requirement=dict(
  note="a simple reference only, to compare your design against",
  cold_plate_face="underside of core base z=-5.1 mm, 65 C fixed or h=5000 W/m2K",
  pad="0.75 mm, k=3 W/mK", potting="1.5 W/mK around the board (or air)"),
 ownership="this is also the thermal/mechanical engineer's project: housing, plate, flow, layout and extra components are his to decide",
 do_not_change="the ELECTRICAL design: core, winding, turns, layers, frequency, resonant tank, operating points and the heat values of the transformer. If a mechanical idea needs an electrical change (e.g. thicker board, different gap, other core), send it back as a request instead of changing it.",
 other_charger_components_assume_typical_values=dict(
  note="not designed by us: use typical market values, replace with real parts or your own numbers, and tell us what you used",
  indicative_loss_W_at_3p3kW_total_charger_loss_about_130_to_200=dict(
   PFC_stage_switches_and_diodes="40-60", PFC_inductor="15-25", LLC_primary_bridge_SiC_or_GaN="15-25", output_rectifier="15-25",
   output_filter_inductor_and_caps="5-15", EMI_filter_and_bulk_caps="5-10", control_and_gate_drive="5-10"),
  coolant="shared loop assumed; temperature rise of the coolant across the charger is for you to estimate from the total loss and flow"),
 free_to_add="any objects around the transformer (housing, brackets, shielding, neighbouring components, spreaders): give their heat emission or losses and material",
 envelope_pump_cost="not specified: choose reasonable values for an OBC housing and state them",
 solver_hint="steady-state; conduction in solids is the minimum, conjugate flow in the plate is welcome; no radiation needed")
json.dump(bc, open(os.path.join(REL, "bc.json"), "w"), indent=1)

op = dict(design="design_v2: grouped P6|S6, 12 layers x 4 oz, N=12:12, 120 kHz LLC, variable DC link, full bridge",
 main_case=dict(battery_V=360, output_kW=3.3, f_sw_kHz=120, I_primary_rms_A=Ip, I_secondary_rms_A=Is,
                heat_copper_W=round(tot_cu, 2), heat_core_W=P_core, heat_total_W=round(tot_cu + P_core, 2)),
 uncertainty="+-15 % on every heat value (coarse mesh, analytic core loss)",
 temperature_note="Maxwell copper loss uses Cu at 20 C; at ~100 C net change est. -5..+5 %. Return copper temperatures and the loss map can be re-run with sigma(T).")
json.dump(op, open(os.path.join(REL, "operating_point.json"), "w"), indent=1)

tm = pd.DataFrame({"body": list(df.body), "T_max_C": "", "T_mean_C": "", "T_min_C": "", "comment": ""})
tm.loc[len(tm)] = ["global_hotspot", "", "", "", "x y z mm and body"]
tm.to_csv(os.path.join(REL, "results_template.csv"), index=False)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [2.2, 1]})
c = cu.copy(); c["layer"] = c.body.str.extract(r"L(\d+)")[0].astype(int); c["ring"] = c.body.str.extract(r"_(R\d)")[0]
piv = c.pivot_table(index="layer", columns="ring", values="heat_W")
piv.plot(kind="bar", ax=ax[0], color=["#c9674a", "#e8b04a"], width=0.8)
ax[0].set_xlabel("copper layer (1-6 primary, 7-12 secondary)"); ax[0].set_ylabel("heat [W]")
ax[0].set_title("Heat per trace, 360 V / 3.3 kW"); ax[0].legend(["inner turn R0", "outer turn R1"])
ax[1].pie([pri, sec, P_core], labels=["primary Cu", "secondary Cu", "core"], autopct="%.1f W", colors=["#c9674a", "#e8b04a", "#6a7f8e"])
ax[1].set_title("Total %.1f W" % (tot_cu + P_core))
fig.tight_layout(); fig.savefig(os.path.join(REL, "heat_map.png"), dpi=160)
