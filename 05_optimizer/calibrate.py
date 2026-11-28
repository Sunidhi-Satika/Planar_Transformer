"""Calibrate / validate the analytic models of engine.py against the 2D FEM-style solver (01_sizing/field2d.py).
Compares, on a designed grid of E64 candidates:  leakage (window part, DC),  AC/DC resistance factor,  P-S capacitance per metre.
Writes calibration.json (K_win and the stagger polynomial) which engine.py loads automatically.
"""
import sys, json, itertools, math
import numpy as np
sys.path.insert(0, "../01_sizing")
import field2d as f2
import physics as ph
from spec import SPEC, MU0, EPS0
import engine as en

CORE = en.core_table()["E64/10/50"]
F = 140e3


def build_rows(seq, t, w, g, pull, dps, dpp, stag, h):
    """Rows for field2d.Layout: per layer t traces; S layers shifted by 'stag'. z stack centred in the window."""
    p = w + g
    z, zc = [], 0.0
    for i in range(len(seq)):
        if i > 0:
            zc += dps if seq[i] != seq[i - 1] else dpp
        z.append(zc)
        zc += h
    zoff = (f2.WIN_H - zc) / 2
    z = [round((v + zoff) / f2.DZ) * f2.DZ for v in z]
    conds = []
    for i, s in enumerate(seq):
        sh = stag if s < 0 else 0.0
        for k in range(t):
            conds.append(dict(layer=i, pol=s, x0=round((pull + sh + k * p) / f2.DX) * f2.DX, w=round(w / f2.DX) * f2.DX))
    return f2.Layout(conds, h, z, zb=(zoff, zoff + zc)), conds, zc


def analytic(seq, t, w, g, pull, dps, dpp, stag, h, f=F, g_=None):
    """Analytic window-part DC leakage, AC factor and Cps' per metre with K_win=1 and no stagger factor (raw model)."""
    co = ph.topology_coeffs(seq)
    p = w + g
    G = co["a_ps"] * dps + co["a_pp"] * dpp + co["c_cu"] * h               # DC: internal flux factor = 1
    Lwin = MU0 * G / p * (t * 2 * CORE["F"])
    delta = ph.skin_depth(f, SPEC.T_cu)
    D = h * math.sqrt(w / p) / delta
    FRavg = np.mean([float(ph.layer_FR(D, co["Ff"][i], co["Fb"][i])) for i in range(len(seq))])
    phi = float(ph.overlap_fraction(stag, t * w + (t - 1) * g))
    Cps_pm = co["n_ps"] * t * ph.plate_C(max(phi, 0.03) * w * 1.0, dps, w, SPEC.eps_r) / 1.0
    return Lwin, FRavg, Cps_pm


def main():
    rows = []
    for topo, L in itertools.product(("alt", "block", "shield", "sandwich", "pairs"), (8, 12)):
        seq = ph.topology_sequence(topo, L)
        if seq is None:
            continue
        for (t, h, w), dps, stag in itertools.product([(2 if L == 12 else 3, 105e-6, 6.0e-3), (2, 140e-6, 4.9e-3)], (0.4e-3, 1.0e-3, 1.8e-3), (0.0, 2.0e-3, 4.0e-3)):
            g = 0.4e-3; pull = 1.0e-3
            if pull + t * w + (t - 1) * g + stag > CORE["win_w"] - 1.0e-3:
                continue
            try:
                Lay, conds, zc = build_rows(seq, t, w, g, pull, dps, 0.12e-3, stag, h)
            except AssertionError:
                continue
            if zc > f2.WIN_H - 0.4e-3:
                continue
            Lfem = 2 * Lay.leakage() * CORE["F"]
            FRfem = Lay.acres(F, 1.0)
            C = Lay.capacitance()
            P = [i for i, c in enumerate(conds) if c["pol"] > 0]
            S = [i for i, c in enumerate(conds) if c["pol"] < 0]
            Cfem = sum(-C[i, j] for i in P for j in S)
            La, FRa, Ca = analytic(seq, t, w, g, pull, dps, 0.12e-3, stag, h)
            rows.append(dict(topo=topo, L=L, t=t, h=h * 1e6, w=w * 1e3, dps=dps * 1e3, stag=stag * 1e3, p=(w + g) * 1e3,
                             L_fem=Lfem * 1e6, L_an=La * 1e6, FR_fem=FRfem, FR_an=FRa, C_fem=Cfem * 1e12, C_an=Ca * 1e12))
            print(f"{topo:8s} L={L:2d} t={t} h={h*1e6:3.0f} w={w*1e3:.1f} dps={dps*1e3:.1f} stag={stag*1e3:.0f} | L fem/an={Lfem*1e6:6.2f}/{La*1e6:6.2f}  FR fem/an={FRfem:5.2f}/{FRa:5.2f}  C'ps fem/an={Cfem*1e12:6.1f}/{Ca*1e12:6.1f} pF/m", flush=True)
    import pandas as pd
    df = pd.DataFrame(rows)
    df["rL"] = df["L_fem"] / df["L_an"]; df["rFR"] = df["FR_fem"] / df["FR_an"]; df["rC"] = df["C_fem"] / df["C_an"].replace(0, np.nan)
    a0 = df[df["stag"] == 0]
    Kwin = float(a0["rL"].median())
    print("\nL_fem/L_an at stag=0: median %.3f  (min %.3f max %.3f)" % (Kwin, a0["rL"].min(), a0["rL"].max()))
    print("by topology:", a0.groupby("topo")["rL"].median().round(3).to_dict())
    print("FR_fem/FR_an : median %.3f  (min %.3f max %.3f)" % (df["rFR"].median(), df["rFR"].min(), df["rFR"].max()))
    print("C_fem/C_an   : median %.3f  (5-95%% %.2f-%.2f)" % (df["rC"].median(), df["rC"].quantile(.05), df["rC"].quantile(.95)))
    df["xb"] = df["stag"] / (df["t"] * df["w"] + (df["t"] - 1) * 0.4)
    df["cL"] = df["rL"] / Kwin
    df["cFR"] = df["rFR"] / df[df["stag"] == 0]["rFR"].median()
    tables = {}
    for topo, g in df.groupby("topo"):
        x = g["xb"].to_numpy(); A = np.vstack([x, x ** 2]).T
        tab = {}
        for key, col in (("L", "cL"), ("FR", "cFR")):
            y = np.log(g[col].clip(lower=1e-3).to_numpy())
            coef, *_ = np.linalg.lstsq(A, y, rcond=None)
            rms = float(np.sqrt(np.mean((np.exp(A @ coef) / np.exp(y) - 1) ** 2)))
            tab[key] = [float(coef[0]), float(coef[1])]; tab[key + "_rms"] = rms
        tables[topo] = tab
        print(f"  stagger fit {topo:8s}: L: exp({tab['L'][0]:.2f}x+{tab['L'][1]:.2f}x^2) rms {tab['L_rms']*100:4.0f}% | FR: exp({tab['FR'][0]:.2f}x+{tab['FR'][1]:.2f}x^2) rms {tab['FR_rms']*100:4.0f}%")
    json.dump(dict(K_win=Kwin, tables=tables, n_points=int(len(df)), rL_spread=[float(a0["rL"].min()), float(a0["rL"].max())],
                   FR_ratio_median=float(df["rFR"].median()), C_ratio_median=float(df["rC"].median())), open("calibration.json", "w"), indent=1)
    df.to_csv("out/calibration_points.csv", index=False)


if __name__ == "__main__":
    main()
