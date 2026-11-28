"""Entry point: sweep -> constrain -> FHA light-load check -> Pareto -> knee -> table + plots.
Usage:  python run_optimizer.py [--quick]
"""
import sys
import time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import engine as en
import physics as ph
import pareto as pa
from spec import SPEC

OUT = "out"
OBJ = ["Ptot", "Ccm", "board_cm2"]          # minimise: total loss [W], CM capacitance [pF], PCB footprint [cm2]
LOGC = ("Ccm",)


def fha_check(df, spec):
    """No-load FHA gain distortion caused by the winding capacitance (only run on survivors: it is the slowest check)."""
    if df.empty:
        return df
    err = ph.fha_distortion(df["f_kHz"].to_numpy() * 1e3, df["Lr"].to_numpy() * 1e-6, df["Lm"].to_numpy() * 1e-6, df["Cpar"].to_numpy() * 1e-12)
    df = df.copy()
    df["FHA_err_pct"] = err * 100
    return df[df["FHA_err_pct"] <= spec.FHA_err_max * 100]


def main(quick=False):
    t0 = time.time()
    spec = SPEC
    print(f"Core constraint: {spec.cores_allowed}  | Lr target = Q*Rac/(2 pi f), Q={spec.Q_target}, Ln in {spec.Ln_list}")
    layers = (4, 8, 12) if quick else en.LAYERS
    df, n_eval = en.run_sweep(spec, layers=layers)
    print(f"evaluated {n_eval:,} candidate combinations in {time.time()-t0:.0f}s; {len(df):,} kept after structural filters")
    df = en.add_derived(df, spec)
    # --- relax ladder on the Lr window (strict = +-10 %)
    sel = pd.DataFrame()
    for tol in (spec.Lr_tol, 0.15, 0.20, 0.25):
        sel = en.apply_constraints(df, spec, lr_tol=tol)
        sel = fha_check(sel, spec)
        print(f"  Lr window +-{tol*100:.0f}% -> {len(sel):,} feasible designs (after SRF, thermal, B, FHA checks)")
        if len(sel) >= 20:
            break
    if sel.empty:
        print("NO FEASIBLE DESIGN. Loosen constraints in spec.py.")
        df.to_csv(f"{OUT}/all_kept.csv", index=False)
        return
    mask = pa.pareto_mask(sel[OBJ].to_numpy())
    front = sel[mask].copy()
    print(f"Pareto-optimal designs: {len(front)}")
    front["knee_score"] = pa.knee_scores(front, OBJ, weights=spec.knee_weights, log_cols=LOGC)
    top = pa.top_distinct(front, front["knee_score"].to_numpy(), n=5)
    sel.to_csv(f"{OUT}/feasible.csv", index=False)
    front.sort_values("knee_score").to_csv(f"{OUT}/pareto_front.csv", index=False)
    top.to_csv(f"{OUT}/top5.csv", index=False)
    show(top, spec)
    corners(front)
    plots(sel, front, top)
    print(f"done in {time.time()-t0:.0f}s -> {OUT}/")


COLS = [("stack", "Stackup"), ("L", "L"), ("oz", "Cu"), ("f_kHz", "f kHz"), ("N", "N"), ("t", "t"), ("w_mm", "w mm"), ("d_ps_mm", "dps mm"),
        ("Lr", "Lr uH"), ("Lr_target_uH", "Lr tgt"), ("Lm", "Lm uH"), ("lg", "gap mm"), ("Cps", "Cps pF"), ("Cintra", "Cintra pF"), ("Ccore", "Ccore pF"),
        ("Ccm", "Ccm pF"), ("SRF", "SRF MHz"), ("SRF_ratio", "SRF/fsw"), ("FHA_err_pct", "FHA %"), ("Pcu_ac", "Pcu W"), ("Pfr", "Pfr W"), ("Pcore", "Pcore W"),
        ("Ptot", "Ptot W"), ("eff_pct", "eff %"), ("dT", "dT K"), ("Bpk", "B T"), ("Lr_tol_pct", "Lr tol%"), ("board_cm2", "PCB cm2")]


def show(top, spec):
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
    t = top[[c for c, _ in COLS]].copy(); t.columns = [n for _, n in COLS]
    print("\n=== TOP 5 'SWEET SPOT' DESIGNS (E64/10/50 only) ===")
    print(t.round(2).T.to_string())


def corners(front):
    print("\n=== Pareto extremes ===")
    for lab, col in (("lowest loss", "Ptot"), ("lowest CM capacitance", "Ccm"), ("smallest PCB", "board_cm2")):
        r = front.sort_values(col).iloc[0]
        print(f"{lab:24s}: {r['stack']:22s} L={int(r['L'])} {r['oz']} f={r['f_kHz']:.0f}k N={int(r['N'])}  Ptot={r['Ptot']:.1f}W Ccm={r['Ccm']:.0f}pF Lr={r['Lr']:.1f}uH PCB={r['board_cm2']:.0f}cm2")


def plots(sel, front, top):
    # 2-D: total loss vs CM capacitance, colour = PCB footprint (core volume is constant for E64)
    fig, ax = plt.subplots(figsize=(8.5, 6))
    sc = ax.scatter(sel["Ccm"], sel["Ptot"], c=sel["board_cm2"], s=6, cmap="viridis", alpha=0.35, label="feasible")
    f = front.sort_values("Ccm")
    ax.plot(f["Ccm"], f["Ptot"], "r.-", lw=1, ms=5, label="Pareto front (3-obj, projected)")
    ax.scatter(top["Ccm"], top["Ptot"], marker="*", s=220, c="gold", edgecolors="k", zorder=5, label="top-5 sweet spots")
    for i, (_, r) in enumerate(top.iterrows(), 1):
        ax.annotate(str(i), (r["Ccm"], r["Ptot"]), textcoords="offset points", xytext=(6, 6), fontsize=10, weight="bold")
    ax.set_xscale("log"); ax.set_xlabel("CM capacitance  Cps + Ccore path  [pF]  (log)"); ax.set_ylabel("total loss  [W]")
    ax.set_title("E64/10/50 planar LLC transformer: loss vs parasitic capacitance")
    plt.colorbar(sc, label="PCB footprint [cm$^2$]"); ax.legend(); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(f"{OUT}/pareto_2d.png", dpi=150); plt.close(fig)
    # 3-D scatter
    fig = plt.figure(figsize=(9, 7)); ax = fig.add_subplot(111, projection="3d")
    ax.scatter(sel["Ccm"], sel["Ptot"], sel["board_cm2"], s=3, c="lightgray", alpha=0.3)
    ax.scatter(front["Ccm"], front["Ptot"], front["board_cm2"], s=14, c=front["knee_score"], cmap="plasma_r")
    ax.scatter(top["Ccm"], top["Ptot"], top["board_cm2"], s=160, marker="*", c="gold", edgecolors="k")
    ax.set_xlabel("Ccm [pF]"); ax.set_ylabel("Ptot [W]"); ax.set_zlabel("PCB [cm$^2$]"); ax.set_title("3-D Pareto set (colour = knee score, low = balanced)")
    fig.tight_layout(); fig.savefig(f"{OUT}/pareto_3d.png", dpi=150); plt.close(fig)
    # Lr / integration view
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.scatter(sel["Lr"], sel["Ptot"], c=sel["Ccm"], s=6, cmap="coolwarm", norm=matplotlib.colors.LogNorm())
    ax.scatter(top["Lr"], top["Ptot"], marker="*", s=200, c="gold", edgecolors="k")
    ax.set_xlabel("integrated leakage Lr [uH] (at f_sw)"); ax.set_ylabel("total loss [W]"); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(f"{OUT}/loss_vs_Lr.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    main("--quick" in sys.argv)
