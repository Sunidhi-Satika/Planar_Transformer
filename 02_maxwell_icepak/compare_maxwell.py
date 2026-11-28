"""Compare a Maxwell 3D run with the optimizer's analytic prediction for the same design (same geometry, NO shunt in either).
Usage: python compare_maxwell.py <run_dir>"""
import sys, os, json, math
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "05_optimizer"))
import physics as ph
from spec import SPEC, MU0, COPPER
import engine as en

run = sys.argv[1]
P = json.load(open(os.path.join(run, "params.json")))
m = pd.read_csv(os.path.join(run, "matrix.csv"))
cols = list(m.columns)
L11, L22, L12 = [float(m[c].iloc[0]) * 1e-3 for c in cols[1:4]]      # nH -> uH
loss = float(pd.read_csv(os.path.join(run, "SolidLoss.csv")).iloc[0, 1]) * 1e-3   # mW -> W
Lsc = L11 + L22 - 2 * L12
Lsc2 = L11 - L12 ** 2 / L22
print(f"MAXWELL  L11={L11:.2f} L22={L22:.2f} L12(Lm)={L12:.2f} uH | leakage L11+L22-2M={Lsc:.2f} uH, L11-M^2/L22={Lsc2:.2f} uH | winding loss={loss:.2f} W")

# analytic prediction for exactly this geometry (no shunt)
seq = P["seq"]; co = ph.topology_coeffs(seq)
h = P["h_mm"] * 1e-3; w = P["w_mm"] * 1e-3; g = P["g_mm"] * 1e-3; p = w + g; t = P["t"]; f = P["f_kHz"] * 1e3
Cc, Fc, pull, ecl = 10.2e-3, 50.8e-3, P["pull_mm"] * 1e-3, P["end_clear_mm"] * 1e-3
k = np.arange(t)
xk = Cc / 2 + pull + w / 2 + k * p; yk = Fc / 2 + ecl + w / 2 + k * p
lsum = float(np.sum(4 * (xk + yk))); lwin = t * 2 * Fc; lend = lsum - lwin
delta = float(ph.skin_depth(f, SPEC.T_cu)); D = h * math.sqrt(w / p) / delta
gint = float(ph.internal_flux_factor(D))
G = co["a_ps"] * P["d_ps_mm"] * 1e-3 + co["a_pp"] * P["d_pp_mm"] * 1e-3 + co["c_cu"] * h * gint
cal = en.load_cal()
Lwin = MU0 * G / p * cal["K_win"] * lwin * 1e6
Lend = MU0 * G / p * cal["K_win"] * lend * 1e6
print(f"ANALYTIC leakage (no shunt, K_end=1): window {Lwin:.2f} + end {Lend:.2f} = {Lwin+Lend:.2f} uH")
Kend = (Lsc - Lwin) / Lend if Lend > 0 else float('nan')
print(f"=> implied end-turn factor K_end = {Kend:.2f}   (optimizer assumed 1.0)")
Lm_target = float(os.environ.get("LM_TARGET", 83.4))
print(f"Lm: Maxwell {L12:.1f} uH vs optimizer target {Lm_target} uH -> gap fringing factor {L12/Lm_target:.2f}")
# copper loss prediction with the same currents
Ilp = P["I_load_pk"] / math.sqrt(2); Im = P["I_mag_pk"] / math.sqrt(2)
Ip = math.sqrt(Ilp ** 2 + Im ** 2)
rho = ph.rho_cu(SPEC.T_cu); Lw = len(seq) // 2
FRs = {1: 0.0, -1: 0.0}
for i in range(len(seq)):
    FRs[seq[i]] += float(ph.layer_FR(D, co["Ff"][i], co["Fb"][i]))
Rdc = rho * lsum / (w * h)
Pan = Ip ** 2 * Rdc * FRs[1] + Ilp ** 2 * Rdc * FRs[-1]
Pdc = Ip ** 2 * Rdc * Lw + Ilp ** 2 * Rdc * Lw
print(f"ANALYTIC winding loss at same currents: DC {Pdc:.1f} W, AC {Pan:.1f} W  | Maxwell {loss:.1f} W -> ratio {loss/Pan:.2f}")
