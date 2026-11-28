import glob, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tb_analyze as a
OUT = "../08_report_figures/"
p = glob.glob("tb_v2_360V/**/*.sdb", recursive=True)[0]
q, t, d, mean, rms, peak, _ = a.analyse(p, f=120e3, n_last=10)
t = np.array(t); T = 1 / 120e3
m = t >= t[-1] - 3 * T
tt = (t[m] - t[m][0]) * 1e6
g = lambda k: np.array(d[k])[m]
fig, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
ax[0].plot(tt, g("E1.V"), color="tab:gray", lw=1.2); ax[0].set_ylabel("bridge voltage [V]"); ax[0].set_title("Design v2 LLC, Twin Builder transient: 360 V battery, 3.3 kW, 120 kHz")
ax[1].plot(tt, g("TFR1P1_1.I1"), label="primary current", lw=1.5); ax[1].plot(tt, g("TFR1P2_1.I2"), label="secondary current", lw=1.5); ax[1].axhline(0, color="k", lw=0.5)
ax[1].set_ylabel("current [A]"); ax[1].legend(loc="upper right", ncol=2)
ax[2].plot(tt, g("C1.V"), color="tab:green", lw=1.5); ax[2].set_ylabel("resonant capacitor voltage [V]"); ax[2].set_xlabel("time [µs]")
for a_ in ax: a_.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(OUT + "fig1_llc_waveforms_twinbuilder.png", dpi=170); plt.close(fig)
# fig 2: design comparison
labels = ["Regular +\nexternal inductor", "Design v1\n(shunt)", "Design v2\n(no shunt)"]
fig, ax = plt.subplots(1, 3, figsize=(11, 4))
ax[0].bar(labels, [0.16, 9.6, 4.55], color=["#c9674a", "#7a7a7a", "#1d9e75"]); ax[0].set_title("Integrated leakage Lr [µH]")
ax[1].bar(labels, [2000, 75, 120], color=["#c9674a", "#7a7a7a", "#1d9e75"]); ax[1].set_yscale("log"); ax[1].set_title("Common-mode capacitance [pF]")
ax[2].bar(labels, [33, 68, 31], color=["#c9674a", "#7a7a7a", "#1d9e75"]); ax[2].set_title("Transformer-stage loss at 360 V, 3.3 kW [W]")
for a_, v in zip(ax, ([0.16, 9.6, 4.55], [2000, 75, 120], [33, 68, 31])):
    for i, x in enumerate(v): a_.text(i, x, f"{x:g}", ha="center", va="bottom", fontsize=9)
    a_.tick_params(axis="x", labelsize=8)
fig.text(0.5, 0.01, "Regular design values are optimizer estimates (not simulated in Maxwell); v1 and v2 from Maxwell/Q3D/converter simulation.", ha="center", fontsize=8)
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(OUT + "fig2_design_comparison.png", dpi=170); plt.close(fig)
# fig 3: operating points (Python converter model)
fig, ax = plt.subplots(figsize=(7, 4))
vb = [250, 360, 450]; pt = [27.0, 31.2, 28.2]; ef = [98.84, 99.06, 99.15]
ax.bar([str(v) + " V" for v in vb], pt, color="#1d9e75"); ax.set_ylabel("transformer loss [W]")
for i, (x, e) in enumerate(zip(pt, ef)): ax.text(i, x, f"{x:.1f} W\n{e:.2f} %", ha="center", va="bottom", fontsize=9)
ax.set_ylim(0, 40); ax.set_title("Design v2: transformer loss across the battery range (2.3 kW at 250 V, 3.3 kW otherwise)")
fig.tight_layout(); fig.savefig(OUT + "fig3_operating_points.png", dpi=170); plt.close(fig)
print("ok")
