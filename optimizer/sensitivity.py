"""Robustness study: how do the best designs change if my uncertain assumptions are wrong?
Varies: magnetic shunt on/off, end-turn leakage multiplier, LLC Q target, cooling, shunt permeability."""
import copy
import numpy as np
import pandas as pd
import engine as en
import pareto as pa
import run_optimizer as ro
from spec import SPEC

OBJ = ro.OBJ


def study(name, spec, shunt=(0, 1)):
    en.SHUNT = shunt
    df, _ = en.run_sweep(spec, verbose=False)
    if df.empty:
        print(f"{name:34s} no candidates"); return None
    df = en.add_derived(df, spec)
    sel = pd.DataFrame()
    for tol in (spec.Lr_tol, 0.15, 0.20, 0.25):
        sel = ro.fha_check(en.apply_constraints(df, spec, lr_tol=tol), spec)
        if len(sel) >= 20:
            break
    if sel.empty:
        print(f"{name:34s} NO FEASIBLE DESIGN (tol up to 25%)"); return None
    front = sel[pa.pareto_mask(sel[OBJ].to_numpy())].copy()
    front["knee"] = pa.knee_scores(front, OBJ, weights=spec.knee_weights, log_cols=ro.LOGC)
    b = front.sort_values("knee").iloc[0]
    print(f"{name:34s} feasible={len(sel):5d} pareto={len(front):3d} | knee: {b['stack']:20s} L={int(b['L']):2d} {b['oz']} f={b['f_kHz']:.0f}k N={int(b['N'])} "
          f"Ptot={b['Ptot']:5.1f}W Ccm={b['Ccm']:5.0f}pF Lr={b['Lr']:5.1f}uH (tgt {b['Lr_target_uH']:.1f}) dT={b['dT']:.0f}K lg={b['lg']:.2f}mm")
    return b


def main():
    print("Baseline and what-if studies (E64 only)\n")
    study("baseline (shunt allowed, mu=8)", SPEC)
    study("NO magnetic shunt", SPEC, shunt=(0,))
    s = copy.deepcopy(SPEC); s.mu_sh = 4.0
    study("shunt mu_r = 4 (weak)", s)
    s = copy.deepcopy(SPEC); s.mu_sh = 15.0
    study("shunt mu_r = 15", s)
    for k in (0.5, 2.0):
        s = copy.deepcopy(SPEC); s.K_end = k
        study(f"end-turn leakage x{k}", s)
        study(f"end-turn leakage x{k}, no shunt", s, shunt=(0,))
    for q in (0.2, 0.25, 0.35, 0.40):
        s = copy.deepcopy(SPEC); s.Q_target = q
        study(f"Q target {q}", s)
    s = copy.deepcopy(SPEC); s.T_cool = 85.0; s.dT_max = 25.0
    study("coolant 85 C (hot-climate worst case)", s)
    s = copy.deepcopy(SPEC); s.R_cu_plate = 1.5; s.R_core_plate = 0.6
    study("thermal path 2x worse", s)
    s = copy.deepcopy(SPEC); s.enforce_isolation = False
    study("isolation rule OFF (dps>=0.1)", s)


if __name__ == "__main__":
    main()
