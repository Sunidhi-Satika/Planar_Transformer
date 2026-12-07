"""Build the baseline conduction mesh (rectilinear hex, conformal zones) from assembly.step.

Core and board are analytic (verified against the STEP volumes); the 24 copper rings are
classified with gmsh point-in-solid tests. Output: baseline.msh (+ zone_meta.json).
Units: mm inside this script, metres in the .msh.
"""
import csv, json, sys, os
import numpy as np
import gmsh
from mshwriter import write_msh

HERE = os.path.dirname(os.path.abspath(__file__))
REL = os.path.join(HERE, "..", "thermal_handoff", "rel_20261128_v1")
H_XY = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5      # in-plane cell size in the core footprint
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "baseline.msh")

# ------------------------------------------------------------------ geometry facts (mm)
CORE_X, CORE_Y = 32.0, 25.4
Z_BASE0, Z_BASE1, Z_PLATE0, Z_PLATE1 = -5.1, 0.0, 5.1, 10.2
LEG_C, LEG_O0 = 5.1, 26.9            # centre leg |x|<=5.1 ; outer legs 26.9<=|x|<=32
Z_GAP0 = 5.1 - 0.573                 # centre-leg gap 0.573 mm at plate side
BOARD_X, BOARD_Y, Z_B0, Z_B1 = 38.0, 44.8, 0.21, 4.89

bodies = list(csv.DictReader(open(os.path.join(REL, "bodies.csv"))))
heat = {b["body"].lower(): float(b["heat_W"]) for b in bodies}
layer_z = {}
for b in bodies:
    n = b["body"]
    if n.startswith(("P_L", "S_L")):
        a, c = b["note"].split("z ")[1].split(" mm")[0].split("..")
        layer_z[n] = (float(a), float(c))

gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.occ.importShapes(os.path.join(REL, "assembly.step"))
gmsh.model.occ.synchronize()
vols = gmsh.model.getEntities(3)
assert len(vols) == 26
# tag order in the STEP: 1 core; 2.. rings (L1 R0, L1 R1, L2 R0 ...) ; 26 PCB
ring_names = [f"{'P' if k <= 6 else 'S'}_L{k}_R{r}" for k in range(1, 13) for r in (0, 1)]
# STEP order is P_L1..P_L6 then S_L7..S_L12 as layer z descends: verified below via bbox z
tag_of = {}
for t in range(2, 26):
    bb = gmsh.model.getBoundingBox(3, t)
    for n in ring_names:
        z0, z1 = layer_z[n]
        r = int(n[-1])
        wide = (bb[3] - bb[0]) > 40
        if abs(bb[2] - z0) < 0.02 and abs(bb[5] - z1) < 0.02 and (wide == (r == 1)):
            tag_of[n] = t
assert len(tag_of) == 24, len(tag_of)
PCB = 26


def inside(tag, x, y, z):
    return gmsh.model.isInside(3, tag, [float(x), float(y), float(z)])


def transitions(tag, pts):
    prev, out = None, []
    for p, q in pts:
        v = inside(tag, *q)
        if v != prev:
            out.append(p); prev = v
    return out


def snap(v, s=0.05):
    return round(round(v / s) * s, 3)


# ------------------------------------------------------------------ key grid lines
kx, ky = {0.0}, {0.0}
for s in (-1, 1):
    for v in (LEG_C, LEG_O0, CORE_X, BOARD_X):
        kx.add(s * v)
    for v in (CORE_Y, BOARD_Y):
        ky.add(s * v)
# PCB slot edges
for y in (0.0, 40.0):
    for p in transitions(PCB, [(x, (x, y, 0.41)) for x in np.arange(-38.5, 38.5, 0.05)]):
        kx.add(snap(p))
for x in (0.0, 30.0):
    for p in transitions(PCB, [(y, (x, y, 0.41)) for y in np.arange(-45.5, 45.5, 0.05)]):
        ky.add(snap(p))
# ring edges (L1 rings; all layers checked identical later)
for n in ("P_L1_R0", "P_L1_R1"):
    t = tag_of[n]; zc = sum(layer_z[n]) / 2
    for y in (-38.0, -30.0, -10.0, 0.0, 10.0, 30.0, 38.0):
        for p in transitions(t, [(x, (x, y, zc)) for x in np.arange(-25, 25.01, 0.05)]):
            kx.add(snap(p))
    for x in (-20.0, -11.0, 0.0, 11.0, 20.0):
        for p in transitions(t, [(yy, (x, yy, zc)) for yy in np.arange(-44, 44.01, 0.05)]):
            ky.add(snap(p))
print("key lines x", len(kx), "y", len(ky), flush=True)


def make_axis(lo, hi, keys, fine_lo, fine_hi, h_fine, h_coarse):
    base = list(np.arange(lo, hi + 1e-9, h_fine)) if False else []
    pts = set(round(k, 3) for k in keys)
    # fine region
    n = int(round((fine_hi - fine_lo) / h_fine))
    pts |= set(np.round(np.linspace(fine_lo, fine_hi, n + 1), 3))
    # coarse tails
    for a, b in ((lo, fine_lo), (fine_hi, hi)):
        m = max(1, int(round(abs(b - a) / h_coarse)))
        pts |= set(np.round(np.linspace(a, b, m + 1), 3))
    pts |= {round(lo, 3), round(hi, 3)}
    pts = sorted(pts)
    keyset = [round(k, 3) for k in keys]
    out = []
    for p in pts:
        if p in keyset or all(abs(p - k) > 0.15 for k in keyset):
            if not out or p - out[-1] > 0.04:
                out.append(p)
    return np.array(out)


xs = make_axis(-BOARD_X, BOARD_X, [k for k in kx if abs(k) <= BOARD_X], -CORE_X, CORE_X, H_XY, 1.0)
ys = make_axis(-BOARD_Y, BOARD_Y, [k for k in ky if abs(k) <= BOARD_Y], -26.0, 26.0, H_XY, 1.0)

zlist = []
zlist += list(np.round(np.linspace(Z_BASE0, Z_BASE1, 6), 4))                     # base: 5 cells
win = sorted(set([0.0] + [v for pair in layer_z.values() for v in pair] + [Z_B0, Z_B1, 5.1, Z_GAP0, 2.25, 2.85]))
zlist += [round(v, 4) for v in win if v > 0.0]
zlist += list(np.round(np.linspace(Z_PLATE0, Z_PLATE1, 6), 4))[1:]               # plate: 5 cells
zs = np.array(sorted(set(round(v, 4) for v in zlist)))
nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
print("grid", nx, ny, nz, "box cells", nx * ny * nz, flush=True)

cx = 0.5 * (xs[1:] + xs[:-1]); cy = 0.5 * (ys[1:] + ys[:-1]); cz = 0.5 * (zs[1:] + zs[:-1])
CX, CY, CZ = np.meshgrid(cx, cy, cz, indexing="ij")
ax, ay = np.abs(CX), np.abs(CY)

names = ["core"] + [n.lower() for n in ring_names] + ["pcb_fr4", "potting", "air_gap"]
Z = {n: i + 1 for i, n in enumerate(names)}
zone = np.zeros((nx, ny, nz), np.int32)

in_foot = (ax < CORE_X) & (ay < CORE_Y)
base = in_foot & (CZ > Z_BASE0) & (CZ < Z_BASE1)
plate = in_foot & (CZ > Z_PLATE0) & (CZ < Z_PLATE1)
win_z = (CZ > Z_BASE1) & (CZ < Z_PLATE0)
cleg = in_foot & win_z & (ax < LEG_C) & (CZ < Z_GAP0)
oleg = in_foot & win_z & (ax > LEG_O0)
core = base | plate | cleg | oleg
zone[core] = Z["core"]
airgap = in_foot & (ax < LEG_C) & (CZ > Z_GAP0) & (CZ < Z_PLATE0)
zone[airgap] = Z["air_gap"]

# PCB footprint mask from STEP at a z between copper layers (full footprint)
cache = os.path.join(HERE, "pcb_mask_%s.npy" % H_XY)
pcb_xy = np.zeros((nx, ny), bool)
for i in range(nx):
    if abs(cx[i]) > BOARD_X:
        continue
    for j in range(ny):
        pcb_xy[i, j] = inside(PCB, cx[i], cy[j], 0.41)
print("pcb footprint cells", int(pcb_xy.sum()), flush=True)
board_z = (CZ > Z_B0) & (CZ < Z_B1)
pcb = board_z & pcb_xy[:, :, None] & (zone == 0)

# copper: classify xy mask once per ring type after checking all layers share the footprint
def ring_mask(tag, zc, xr, yr):
    m = np.zeros((nx, ny), bool)
    ii = np.where((cx > xr[0]) & (cx < xr[1]))[0]; jj = np.where((cy > yr[0]) & (cy < yr[1]))[0]
    for i in ii:
        for j in jj:
            m[i, j] = inside(tag, cx[i], cy[j], zc)
    return m


def coarse(tag, zc, xr, yr, st=2.0):
    return np.array([[inside(tag, x, y, zc) for x in np.arange(xr[0] + st / 2, xr[1], st)]
                     for y in np.arange(yr[0] + st / 2, yr[1], st)])


same = True
for r, (xr, yr) in {0: ((-15.8, 15.8), (-34.6, 34.6)), 1: ((-24.2, 24.2), (-43.0, 43.0))}.items():
    ref = coarse(tag_of[f"P_L1_R{r}"], sum(layer_z[f"P_L1_R{r}"]) / 2, xr, yr)
    for n in ring_names:
        if n.endswith(f"R{r}"):
            c = coarse(tag_of[n], sum(layer_z[n]) / 2, xr, yr)
            if not np.array_equal(c, ref):
                same = False; print("ring footprint differs:", n)
print("all layers share ring footprints:", same, flush=True)
rm = {0: ring_mask(tag_of["P_L1_R0"], sum(layer_z["P_L1_R0"]) / 2, (-15.8, 15.8), (-34.6, 34.6)),
      1: ring_mask(tag_of["P_L1_R1"], sum(layer_z["P_L1_R1"]) / 2, (-24.2, 24.2), (-43.0, 43.0))}
if not same:
    raise SystemExit("ring footprints differ between layers: per-ring masks needed")
for n in ring_names:
    z0, z1 = layer_z[n]
    zm = (CZ > z0) & (CZ < z1)
    m = rm[int(n[-1])][:, :, None] & zm
    zone[m] = Z[n.lower()]
pcb &= (zone == 0)
zone[pcb] = Z["pcb_fr4"]
pot = in_foot & win_z & (zone == 0)
zone[pot] = Z["potting"]

# ------------------------------------------------------------------ report + write
vol = {}
dx = np.diff(xs)[:, None, None]; dy = np.diff(ys)[None, :, None]; dz = np.diff(zs)[None, None, :]
CV = dx * dy * dz  # mm3
for n in names:
    vol[n] = float(CV[zone == Z[n]].sum()) if (zone == Z[n]).any() else 0.0
print("volumes mm3:", {k: round(v, 1) for k, v in vol.items() if k in ("core", "pcb_fr4", "potting", "air_gap")})
cu_v = sum(vol[n.lower()] for n in ring_names)
print("copper total mm3 %.1f (STEP %.1f)" % (cu_v, 12 * (188.16 + 263.424)))
qtot = 0.0
for n in ring_names + ["Core"]:
    qtot += heat[n.lower()]
print("heat sum W", round(qtot, 3))
BND_NAMES = ("adiabatic", "coldplate", "side_low", "side_up", "overhang", "top")


def bnd_rule(d, both, L, H, pi, pj, pk):
    """Split boundary faces into named wall zones (1-based index into BND_NAMES; 0 = interior).
    coldplate: core underside z=-5.1 | side_low/side_up: vertical core faces at the footprint edge,
    z-centre <=0 / >0 | overhang: underside of the board outside the core footprint | top: z=10.2."""
    b = ~both
    low_face = (L == 0)                       # existing cell lies on the high side of the face
    arr = (pi, pj, pk)[d]
    idx = [pi.copy(), pj.copy(), pk.copy()]
    idx[d] = np.where(low_face, arr, arr - 1)
    ei, ej, ek = [np.clip(a, 0, s - 1) for a, s in zip(idx, (nx, ny, nz))]
    zc = zone[ei, ej, ek]
    is_core = zc == Z["core"]
    # board stack = FR4 or copper: S_L12 (z 0.21..0.35) lies on the board underside and its R1 ring
    # reaches |y|<43, outside the core footprint, so copper faces belong to the overhang too.
    is_pcb = (zc == Z["pcb_fr4"]) | ((zc >= Z["p_l1_r0"]) & (zc <= Z["s_l12_r1"]))
    plane = (xs, ys, zs)[d][arr]
    bz = np.where(b, 1, 0)
    if d == 2:
        bz = np.where(b & low_face & is_core & np.isclose(plane, Z_BASE0), 2, bz)
        bz = np.where(b & ~low_face & is_core & np.isclose(plane, Z_PLATE1), 6, bz)
        outside = (np.abs(cx[ei]) > CORE_X) | (np.abs(cy[ej]) > CORE_Y)
        bz = np.where(b & low_face & is_pcb & np.isclose(plane, Z_B0) & outside, 5, bz)
    else:
        edge = CORE_X if d == 0 else CORE_Y
        side = b & is_core & np.isclose(np.abs(plane), edge)
        bz = np.where(side & (cz[ek] <= 0.0), 3, bz)
        bz = np.where(side & (cz[ek] > 0.0), 4, bz)
    dd = (np.diff(xs), np.diff(ys), np.diff(zs))
    o1, o2 = [k for k in range(3) if k != d]
    area = dd[o1][(pi, pj, pk)[o1]] * dd[o2][(pi, pj, pk)[o2]]
    for k in range(1, len(BND_NAMES) + 1):
        BND_AREA[BND_NAMES[k - 1]] += float(area[bz == k].sum())
    return bz


BND_AREA = {n: 0.0 for n in BND_NAMES}


info = write_msh(OUT, xs / 1000, ys / 1000, zs / 1000, zone, names, bnd_names=BND_NAMES,
                 bnd_rule=bnd_rule, flip=True)
print("mesh written", OUT, {k: info[k] for k in ("ncell", "nface", "nnode")}, flush=True)
print("wall zone areas mm2:", {k: round(v, 1) for k, v in BND_AREA.items()}, flush=True)
meta = dict(names=names, vol_mm3=vol, heat_W={k: heat.get(k, 0.0) for k in names},
            cells={n: int((zone == Z[n]).sum()) for n in names}, wall_area_mm2=BND_AREA, nx=nx, ny=ny, nz=nz, h_xy=H_XY,
            x=[float(xs[0]), float(xs[-1])], y=[float(ys[0]), float(ys[-1])], z=[float(zs[0]), float(zs[-1])])
json.dump(meta, open(os.path.splitext(OUT)[0] + "_meta.json", "w"), indent=1)
