"""Draw the solved v2 fields on the XZ mid-plane from the exported grids (no re-solve): |B| with flux lines, |J| in the copper, and a zoom on the gap."""
import json, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
P = json.load(open("runs/free_d1_block_L12_4oz_120k_N12_nosh_fast/params.json"))
OUT = "../08_report_figures/"
def load(f):
    d = np.loadtxt(f, skiprows=2)
    x, z = np.unique(d[:, 0]) * 1e3, np.unique(d[:, 2]) * 1e3
    shp = (len(x), len(z))
    re = d[:, 3:6].reshape(shp + (3,)); im = d[:, 6:9].reshape(shp + (3,))
    return x, z, re, im
x, z, Bre, Bim = load("fields/B_xz.fld"); _, _, Jre, Jim = load("fields/J_xz.fld")
Bmag = np.sqrt(np.sum(Bre ** 2 + Bim ** 2, axis=2)) * 1e3          # peak |B| in mT (complex amplitude -> sqrt(re^2+im^2))
Jmag = np.sqrt(np.sum(Jre ** 2 + Jim ** 2, axis=2)) / 1e6           # A/mm2 peak
# geometry (same numbers the model was built from)
C, WW, WH, A_, LG = 10.2, 21.8, 5.1, 64.0, P["lg_mm"]
W, G, PULL, h, t = P["w_mm"], P["g_mm"], P["pull_mm"], P["h_mm"], P["t"]
seq = P["seq"]; L = len(seq); zs = []; zc = 0.0
for i in range(L):
    if i > 0: zc += P["d_ps_mm"] if seq[i] != seq[i - 1] else P["d_pp_mm"]
    zs.append(zc); zc += h
HS = zc; zb = (WH - HS) / 2; ztop = zb + HS
def core_patches(ax, lw=1.0):
    for (x0, z0, w, hh) in [(-A_ / 2, -WH, A_, WH), (-C / 2, 0, C, WH - LG), (-A_ / 2, 0, A_ / 2 - C / 2 - WW, WH), (C / 2 + WW, 0, A_ / 2 - C / 2 - WW, WH), (-A_ / 2, WH, A_, WH)]:
        ax.add_patch(Rectangle((x0, z0), w, hh, fill=False, ec="k", lw=lw))
def copper_patches(ax, fill=False, lw=0.6, color="k"):
    for i in range(L):
        z0 = ztop - zs[i] - h
        for r in range(t):
            X = C / 2 + PULL + W / 2 + r * (W + G)
            for s in (-1, 1):
                ax.add_patch(Rectangle((s * X - W / 2, z0), W, h, fill=fill, ec=color, lw=lw))
# ---------- figure 6: |B| + flux lines, whole cross-section
fig, ax = plt.subplots(figsize=(12, 4.8))
X, Z = np.meshgrid(x, z, indexing="ij")
core = np.zeros_like(Bmag, bool)
im = ax.pcolormesh(X, Z, Bmag, cmap="turbo", shading="auto", vmin=0, vmax=np.percentile(Bmag, 99.5))
Bx = Bre[:, :, 0] + 0 * Bre[:, :, 0]; Bz = Bre[:, :, 2]
ax.streamplot(x, z, Bx.T, Bz.T, color="white", density=2.2, linewidth=0.5, arrowsize=0.6)
core_patches(ax); copper_patches(ax)
ax.set_aspect("equal"); ax.set_xlim(-34, 34); ax.set_ylim(-6, 11)
ax.set_xlabel("x [mm]"); ax.set_ylabel("z [mm]"); ax.set_title("Design v2 at 120 kHz, 360 V point currents: peak |B| and flux lines on the y = 0 cross-section")
cb = fig.colorbar(im, ax=ax, shrink=0.8); cb.set_label("peak |B| [mT]")
ax.text(-33.5, 9.3, "plate", fontsize=8); ax.text(-33.5, -3.0, "E-core base", fontsize=8); ax.text(-3.2, 2.3, "centre leg\n(gap at top)", fontsize=7, color="w")
fig.savefig(OUT + "fig6_B_field_fluxlines_v2.png", dpi=170, bbox_inches="tight"); plt.close(fig)
# ---------- figure 7: |J| in copper from the fine grid (0.02 mm in z resolves the 0.14 mm layers)
dj = np.loadtxt("fields/J_xz_fine.fld", skiprows=2)
xj, zj = np.unique(dj[:, 0]) * 1e3, np.unique(dj[:, 2]) * 1e3
Jf = np.sqrt(np.sum(dj[:, 3:6] ** 2 + dj[:, 6:9] ** 2, axis=1)).reshape(len(xj), len(zj)) / 1e6
XJ, ZJ = np.meshgrid(xj, zj, indexing="ij")
Jmk = np.ma.masked_where(Jf < 0.5, Jf)
fig, axs = plt.subplots(2, 1, figsize=(11, 7.6), gridspec_kw={"height_ratios": [1, 1]})
for ax, (zlo, zhi, ttl) in zip(axs, ((2.9, 5.0, "primary group (layers 1-6)"), (0.0, 2.1, "secondary group (layers 7-12)"))):
    im = ax.pcolormesh(XJ, ZJ, Jmk, cmap="inferno", shading="auto", vmin=0, vmax=np.nanpercentile(Jf[Jf > 0.5], 99.3))
    copper_patches(ax, lw=0.35, color="0.55")
    ax.set_aspect("auto"); ax.set_xlim(6.5, 26); ax.set_ylim(zlo, zhi); ax.set_ylabel("z [mm]"); ax.set_title("Peak current density: " + ttl)
axs[1].set_xlabel("x [mm]  (right-hand window; centre-leg face at x = 5.1, outer leg at x = 26.9)")
cb = fig.colorbar(im, ax=axs, shrink=0.9, pad=0.02); cb.set_label("peak |J| [A/mm²]")
fig.savefig(OUT + "fig7_current_density_copper_v2.png", dpi=170, bbox_inches="tight"); plt.close(fig)
# ---------- figure 8: gap fringing zoom
fig, ax = plt.subplots(figsize=(8.5, 5))
im = ax.pcolormesh(X, Z, Bmag, cmap="turbo", shading="auto", vmin=0, vmax=np.percentile(Bmag, 99.5))
ax.streamplot(x, z, Bx.T, Bz.T, color="white", density=4.0, linewidth=0.5, arrowsize=0.5)
core_patches(ax, 1.2); copper_patches(ax, lw=0.5)
ax.set_aspect("equal"); ax.set_xlim(-14, 14); ax.set_ylim(-1, 8)
ax.set_xlabel("x [mm]"); ax.set_ylabel("z [mm]"); ax.set_title("Gap region: fringing flux near the centre-leg gap (%.2f mm)" % LG)
cb = fig.colorbar(im, ax=ax, shrink=0.9); cb.set_label("peak |B| [mT]")
fig.savefig(OUT + "fig8_gap_fringing_zoom_v2.png", dpi=170, bbox_inches="tight"); plt.close(fig)
print("peak B in core (mT): %.0f ; max |J| in copper: %.1f A/mm2 ; stack %.2f mm, z %.2f..%.2f" % (Bmag.max(), Jmag.max(), HS, zb, ztop))
