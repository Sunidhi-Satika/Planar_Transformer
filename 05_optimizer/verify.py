"""Verify the top-5 analytic designs with the 2D field solver (independent model). Shunt, HF-drop and end turns are NOT in the FEM,
so we compare the shared physics: window leakage (DC, no shunt), AC factor at f_sw, and P-S capacitance per metre."""
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, "../01_sizing")
import calibrate as cb
import field2d as f2
import physics as ph
from spec import SPEC, COPPER

top = pd.read_csv("out/top5.csv")
rows = []
for i, r in top.iterrows():
    seq = ph.topology_sequence(r["topo"], int(r["L"]))
    h = COPPER[r["cu"]]; w = r["w_mm"] * 1e-3; g = max(SPEC.min_turn_gap[h], 0.3e-3); t = int(r["t"])
    pull = r["pull_mm"] * 1e-3; dps = r["d_ps_mm"] * 1e-3; stag = r["stag_mm"] * 1e-3
    f = r["f_kHz"] * 1e3
    Lay, conds, zc = cb.build_rows(seq, t, w, g, pull, dps, SPEC.d_pp, stag, h)
    Lfem = 2 * Lay.leakage() * cb.CORE["F"]
    FRfem = Lay.acres(f, 1.0)
    C = Lay.capacitance()
    P = [k for k, c in enumerate(conds) if c["pol"] > 0]; S = [k for k, c in enumerate(conds) if c["pol"] < 0]
    Cfem = sum(-C[a, b] for a in P for b in S)
    La, FRa, Ca = cb.analytic(seq, t, w, g, pull, dps, SPEC.d_pp, stag, h, f=f)
    rows.append(dict(design=i + 1, stack=r["stack"], L_win_fem_uH=Lfem * 1e6, L_win_an_uH=La * 1e6, FR_fem=FRfem, FR_an=FRa, Cps_fem_pF_per_m=Cfem * 1e12, Cps_an_pF_per_m=Ca * 1e12))
df = pd.DataFrame(rows)
df["L_ratio"] = df["L_win_fem_uH"] / df["L_win_an_uH"]; df["FR_ratio"] = df["FR_fem"] / df["FR_an"]; df["C_ratio"] = df["Cps_fem_pF_per_m"] / df["Cps_an_pF_per_m"]
pd.set_option("display.width", 220)
print(df.round(3).to_string(index=False))
df.to_csv("out/verify_top5.csv", index=False)
