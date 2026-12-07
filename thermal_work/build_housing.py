"""Stage 2 mesh: transformer (as build_mesh.py) inside an aluminium housing with a coolant channel.

usage: python build_housing.py <h_xy> <out_prefix> [plain,parallel,pins] [nz_channel]
writes <out_prefix>_<option>.msh + _meta.json for every channel option listed (default all three).

Housing (all rectilinear blocks, mm; transformer geometry unchanged, origin at core centre):
  al_base : base plate z -11.1..-5.1 over the housing (x +-42, y +-48.8) with a cradle pocket for the
            core base (pocket floor at z -5.1, floor 2 mm thick over the channel), and the region outside
            the core footprint raised to z 0.21 = cradle walls round the core base + raised pads under
            the whole board overhang + rim out to the housing wall.
  al_wall : housing wall |x| 39..42 or |y| 45.8..48.8 (1 mm air gap to the board edge), z 0.21..10.2,
            joining base and lid (modelled monolithic: no joint resistance).
  al_lid  : lid z 10.2..13.2 over the whole housing, plus a 3 mm skirt round the ferrite plate sides
            (z 5.1..10.2). Skirt does not touch the board (0.21 mm void above the board top).
  coolant : channel z -11.1..-7.1, |y| < 32.5, through the full housing length (flow +x), plus a 40 mm
            upstream and 40 mm downstream fluid-only extension. Channel bottom = adiabatic cover.
  fins    : under the core footprint (|x| < 32), full channel height:
            parallel = 21 fins 1 mm thick, 2 mm gaps, along x ; pins = 2x2 mm square pins, pitch 4 mm,
            alternate rows offset 2 mm (staggered) ; plain = none.
Thin layers are NOT meshed: every transformer/aluminium contact face is a two-sided wall that carries
the pad/filler as a thin-wall resistance (same treatment as stage 1):
  pad_base (core underside), pad_top (ferrite plate top), fill_side (vertical core/potting faces),
  fill_overhang (board/copper underside on the raised pads). Fluid/solid faces: two-sided wall 'wet'.
Voids (air inside the sealed housing) are not meshed: adiabatic.
"""
import csv, json, sys, os
import numpy as np
import gmsh
from mshwriter import write_msh

HERE = os.path.dirname(os.path.abspath(__file__))
REL = os.path.join(HERE, "..", "thermal_handoff", "rel_20261128_v1")
H_XY = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
PREFIX = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "housing")
OPTIONS = sys.argv[3].split(",") if len(sys.argv) > 3 else ["plain", "parallel", "pins"]
NZ_CH = int(sys.argv[4]) if len(sys.argv) > 4 else 12

# ------------------------------------------------------------------ transformer geometry (mm)
CORE_X, CORE_Y = 32.0, 25.4
Z_BASE0, Z_BASE1, Z_PLATE0, Z_PLATE1 = -5.1, 0.0, 5.1, 10.2
LEG_C, LEG_O0 = 5.1, 26.9
Z_GAP0 = 5.1 - 0.573
BOARD_X, BOARD_Y, Z_B0, Z_B1 = 38.0, 44.8, 0.21, 4.89
# ------------------------------------------------------------------ housing geometry (mm)
X_GAP, X_WALL = 39.0, 42.0
Y_GAP, Y_WALL = 45.8, 48.8
SKIRT = 3.0
Z_FLOOR0, Z_CH0, Z_LID1 = -7.1, -11.1, 13.2
CH_Y = 32.5
X_IN, X_OUT = -X_WALL - 40.0, X_WALL + 40.0   # 40 mm outlet run: pin wakes reached a 10 mm outlet (backflow)
FIN_X = 32.0
PAR_FINS = [(-30.5 + 3 * j, -29.5 + 3 * j) for j in range(21)]
PINS = [(-30 + 4 * i, (-30 if i % 2 == 0 else -28) + 4 * j)
        for i in range(16) for j in range(16 if i % 2 == 0 else 15)]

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
assert len(gmsh.model.getEntities(3)) == 26
ring_names = [f"{'P' if k <= 6 else 'S'}_L{k}_R{r}" for k in range(1, 13) for r in (0, 1)]
tag_of = {}
for t in range(2, 26):
    bb = gmsh.model.getBoundingBox(3, t)
    for n in ring_names:
        z0, z1 = layer_z[n]
        wide = (bb[3] - bb[0]) > 40
        if abs(bb[2] - z0) < 0.02 and abs(bb[5] - z1) < 0.02 and (wide == (int(n[-1]) == 1)):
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
    for v in (LEG_C, LEG_O0, CORE_X, CORE_X + SKIRT, BOARD_X, X_GAP, X_WALL):
        kx.add(s * v)
    for v in (CORE_Y, CORE_Y + SKIRT, CH_Y, BOARD_Y, Y_GAP, Y_WALL):
        ky.add(s * v)
for y in (0.0, 40.0):
    for p in transitions(PCB, [(x, (x, y, 0.41)) for x in np.arange(-38.5, 38.5, 0.05)]):
        kx.add(snap(p))
for x in (0.0, 30.0):
    for p in transitions(PCB, [(y, (x, y, 0.41)) for y in np.arange(-45.5, 45.5, 0.05)]):
        ky.add(snap(p))
for n in ("P_L1_R0", "P_L1_R1"):
    t = tag_of[n]; zc = sum(layer_z[n]) / 2
    for y in (-38.0, -30.0, -10.0, 0.0, 10.0, 30.0, 38.0):
        for p in transitions(t, [(x, (x, y, zc)) for x in np.arange(-25, 25.01, 0.05)]):
            kx.add(snap(p))
    for x in (-20.0, -11.0, 0.0, 11.0, 20.0):
        for p in transitions(t, [(yy, (x, yy, zc)) for yy in np.arange(-44, 44.01, 0.05)]):
            ky.add(snap(p))
# fin / pin edges (all on the 0.5 mm lattice)
if "parallel" in OPTIONS:
    for a_, b_ in PAR_FINS:
        ky |= {a_, b_}
if "pins" in OPTIONS:
    for xc, yc in PINS:
        kx |= {xc - 1.0, xc + 1.0}; ky |= {yc - 1.0, yc + 1.0}
print("key lines x", len(kx), "y", len(ky), flush=True)


def make_axis(lo, hi, keys, fine_lo, fine_hi, h_fine, h_coarse):
    pts = set(round(k, 3) for k in keys)
    n = int(round((fine_hi - fine_lo) / h_fine))
    pts |= set(np.round(np.linspace(fine_lo, fine_hi, n + 1), 3))
    for a, b in ((lo, fine_lo), (fine_hi, hi)):
        m = max(1, int(round(abs(b - a) / h_coarse)))
        pts |= set(np.round(np.linspace(a, b, m + 1), 3))
    pts |= {round(lo, 3), round(hi, 3)}
    keyset = [round(k, 3) for k in keys]
    out = []
    for p in sorted(pts):
        if p in keyset or all(abs(p - k) > 0.15 for k in keyset):
            if not out or p - out[-1] > 0.04:
                out.append(p)
    return np.array(out)


xs = make_axis(X_IN, X_OUT, [k for k in kx if X_IN <= k <= X_OUT], -CORE_X, CORE_X, H_XY, max(1.0, H_XY))
ys = make_axis(-Y_WALL, Y_WALL, [k for k in ky if abs(k) <= Y_WALL], -CH_Y, CH_Y, H_XY, max(1.0, H_XY))
# every housing / fin / pin edge must be a grid line (the merge filter may drop a key line that sits
# within 0.15 mm of another key line; fail loudly rather than staircase a fin)
need_x = [s_ * v for v in (CORE_X, CORE_X + SKIRT, BOARD_X, X_GAP, X_WALL) for s_ in (-1, 1)]
need_y = [s_ * v for v in (CORE_Y, CORE_Y + SKIRT, CH_Y, BOARD_Y, Y_GAP, Y_WALL) for s_ in (-1, 1)]
if "parallel" in OPTIONS:
    need_y += [e for f in PAR_FINS for e in f]
if "pins" in OPTIONS:
    need_x += [e for xc, _ in PINS for e in (xc - 1, xc + 1)]
    need_y += [e for _, yc in PINS for e in (yc - 1, yc + 1)]
lost = [("x", v) for v in need_x if np.min(np.abs(xs - v)) > 1e-6] + [("y", v) for v in need_y if np.min(np.abs(ys - v)) > 1e-6]
if lost:
    print("WARNING grid lines lost (features snap to the nearest line):", sorted(set(lost))[:20], flush=True)

zlist = []
zlist += list(np.round(np.linspace(Z_CH0, Z_FLOOR0, NZ_CH + 1), 4))            # channel
zlist += list(np.round(np.linspace(Z_FLOOR0, Z_BASE0, 5), 4))                 # pocket floor 2 mm
zlist += list(np.round(np.linspace(Z_BASE0, Z_BASE1, 6), 4))                  # core base: 5 cells
win = sorted(set([0.0] + [v for pair in layer_z.values() for v in pair] + [Z_B0, Z_B1, 5.1, Z_GAP0, 2.25, 2.85]))
zlist += [round(v, 4) for v in win if v > 0.0]
zlist += list(np.round(np.linspace(Z_PLATE0, Z_PLATE1, 6), 4))[1:]
zlist += list(np.round(np.linspace(Z_PLATE1, Z_LID1, 4), 4))[1:]              # lid: 3 cells
zs = np.array(sorted(set(round(v, 4) for v in zlist)))
nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
print("grid", nx, ny, nz, "box cells", nx * ny * nz, flush=True)

cx = 0.5 * (xs[1:] + xs[:-1]); cy = 0.5 * (ys[1:] + ys[:-1]); cz = 0.5 * (zs[1:] + zs[:-1])
CX, CY, CZ = np.meshgrid(cx, cy, cz, indexing="ij")
ax, ay = np.abs(CX), np.abs(CY)

TR_NAMES = ["core"] + [n.lower() for n in ring_names] + ["pcb_fr4", "potting", "air_gap"]
AL_NAMES = ["al_base", "al_wall", "al_lid", "fins"]
names = TR_NAMES + AL_NAMES + ["coolant"]
Z = {n: i + 1 for i, n in enumerate(names)}
GROUP = np.zeros(len(names) + 1, np.int8)                 # 1 transformer, 2 aluminium, 3 fluid
for n in TR_NAMES:
    GROUP[Z[n]] = 1
for n in AL_NAMES:
    GROUP[Z[n]] = 2
GROUP[Z["coolant"]] = 3

zone = np.zeros((nx, ny, nz), np.int32)
in_house = (ax < X_WALL) & (ay < Y_WALL)
in_foot = (ax < CORE_X) & (ay < CORE_Y)
base = in_foot & (CZ > Z_BASE0) & (CZ < Z_BASE1)
plate = in_foot & (CZ > Z_PLATE0) & (CZ < Z_PLATE1)
win_z = (CZ > Z_BASE1) & (CZ < Z_PLATE0)
cleg = in_foot & win_z & (ax < LEG_C) & (CZ < Z_GAP0)
oleg = in_foot & win_z & (ax > LEG_O0)
zone[base | plate | cleg | oleg] = Z["core"]
zone[in_foot & (ax < LEG_C) & (CZ > Z_GAP0) & (CZ < Z_PLATE0)] = Z["air_gap"]

pcb_xy = np.zeros((nx, ny), bool)
for i in range(nx):
    if abs(cx[i]) > BOARD_X:
        continue
    for j in range(ny):
        if abs(cy[j]) < BOARD_Y:
            pcb_xy[i, j] = inside(PCB, cx[i], cy[j], 0.41)
print("pcb footprint cells", int(pcb_xy.sum()), flush=True)
pcb = (CZ > Z_B0) & (CZ < Z_B1) & pcb_xy[:, :, None] & (zone == 0)


def ring_mask(tag, zc, xr, yr):
    m = np.zeros((nx, ny), bool)
    ii = np.where((cx > xr[0]) & (cx < xr[1]))[0]; jj = np.where((cy > yr[0]) & (cy < yr[1]))[0]
    for i in ii:
        for j in jj:
            m[i, j] = inside(tag, cx[i], cy[j], zc)
    return m


# build_mesh.py verified that all 12 layers share the two ring footprints
rm = {0: ring_mask(tag_of["P_L1_R0"], sum(layer_z["P_L1_R0"]) / 2, (-15.8, 15.8), (-34.6, 34.6)),
      1: ring_mask(tag_of["P_L1_R1"], sum(layer_z["P_L1_R1"]) / 2, (-24.2, 24.2), (-43.0, 43.0))}
for n in ring_names:
    z0, z1 = layer_z[n]
    zone[rm[int(n[-1])][:, :, None] & (CZ > z0) & (CZ < z1)] = Z[n.lower()]
pcb &= (zone == 0)
zone[pcb] = Z["pcb_fr4"]
zone[in_foot & win_z & (zone == 0)] = Z["potting"]
tr_zone = zone.copy()

# ------------------------------------------------------------------ housing (option independent)
channel_box = (CZ > Z_CH0) & (CZ < Z_FLOOR0) & (ay < CH_Y) & (CX > X_IN) & (CX < X_OUT)
free = zone == 0
al_base = free & in_house & ~channel_box & (
    ((CZ > Z_CH0) & (CZ < Z_BASE0)) | ((CZ > Z_BASE0) & (CZ < Z_B0) & ~in_foot))
zone[al_base] = Z["al_base"]
ring = in_house & ((ax > X_GAP) | (ay > Y_GAP))
zone[(zone == 0) & ring & (CZ > Z_B0) & (CZ < Z_PLATE1)] = Z["al_wall"]
skirt = (CZ > Z_PLATE0) & (CZ < Z_PLATE1) & ~in_foot & (ax < CORE_X + SKIRT) & (ay < CORE_Y + SKIRT)
lid = in_house & (CZ > Z_PLATE1) & (CZ < Z_LID1)
zone[(zone == 0) & (skirt | lid)] = Z["al_lid"]
housing_zone = zone.copy()


def fin_mask(option):
    m = np.zeros_like(channel_box)
    if option == "parallel":
        for a_, b_ in PAR_FINS:
            m |= (CY > a_) & (CY < b_)
    elif option == "pins":
        for xc, yc in PINS:
            m |= (np.abs(CX - xc) < 1.0) & (np.abs(CY - yc) < 1.0)
    return m & channel_box & (ax < FIN_X)


GEO_AREA = {}


def bnd_rule_factory(zone, AREA):
    BND = ("adiabatic", "inlet", "outlet", "wet", "pad_base", "pad_top", "fill_side", "fill_overhang")
    ID = {n: i + 1 for i, n in enumerate(BND)}

    def rule(d, both, L, H, pi, pj, pk):
        arr = (pi, pj, pk)[d]
        lo = [pi.copy(), pj.copy(), pk.copy()]; lo[d] = arr - 1
        hi = [pi.copy(), pj.copy(), pk.copy()]
        lo = [np.clip(a_, 0, s_ - 1) for a_, s_ in zip(lo, (nx, ny, nz))]
        hi = [np.clip(a_, 0, s_ - 1) for a_, s_ in zip(hi, (nx, ny, nz))]
        zl = np.where(L > 0, zone[lo[0], lo[1], lo[2]], 0)
        zh = np.where(H > 0, zone[hi[0], hi[1], hi[2]], 0)
        gl, gh = GROUP[zl], GROUP[zh]
        plane = (xs, ys, zs)[d][arr]
        bz = np.zeros(len(L), np.int64)
        one = ~both
        bz[one] = ID["adiabatic"]
        if d == 0:
            fl = (gl == 3) | (gh == 3)
            bz[one & fl & np.isclose(plane, X_IN)] = ID["inlet"]
            bz[one & fl & np.isclose(plane, X_OUT)] = ID["outlet"]
        pair = both & (gl != gh)
        assert not np.any(pair & (((gl == 1) & (gh == 3)) | ((gl == 3) & (gh == 1)))), "fluid touches transformer"
        bz[pair & ((gl == 3) | (gh == 3))] = ID["wet"]
        ta = pair & (((gl == 1) & (gh == 2)) | ((gl == 2) & (gh == 1)))
        if d == 2:
            bz[ta & np.isclose(plane, Z_BASE0)] = ID["pad_base"]
            bz[ta & np.isclose(plane, Z_PLATE1)] = ID["pad_top"]
            bz[ta & np.isclose(plane, Z_B0)] = ID["fill_overhang"]
            assert not np.any(ta & ~(np.isclose(plane, Z_BASE0) | np.isclose(plane, Z_PLATE1) | np.isclose(plane, Z_B0))), \
                "unexpected horizontal transformer/aluminium contact"
        else:
            bz[ta] = ID["fill_side"]
        dd = (np.diff(xs), np.diff(ys), np.diff(zs))
        o1, o2 = [k for k in range(3) if k != d]
        area = dd[o1][(pi, pj, pk)[o1]] * dd[o2][(pi, pj, pk)[o2]]
        for n, i in ID.items():
            AREA[n] = AREA.get(n, 0.0) + float(area[bz == i].sum())
        return bz
    return rule, BND


dx = np.diff(xs)[:, None, None]; dy = np.diff(ys)[None, :, None]; dz = np.diff(zs)[None, None, :]
CV = dx * dy * dz
qtot = sum(heat[n.lower()] for n in ring_names + ["Core"])
print("heat sum W", round(qtot, 3), flush=True)
for opt in OPTIONS:
    zone = housing_zone.copy()
    fm = fin_mask(opt)
    zone[fm] = Z["fins"]
    zone[channel_box & ~fm & (zone == 0)] = Z["coolant"]
    vol = {n: float(CV[zone == Z[n]].sum()) for n in names}
    AREA = {}
    rule, BND = bnd_rule_factory(zone, AREA)
    out = "%s_%s.msh" % (PREFIX, opt)
    info = write_msh(out, xs / 1000, ys / 1000, zs / 1000, zone, names, bnd_names=BND, bnd_rule=rule, flip=True,
                     cell_types={"coolant": "fluid"},
                     bnd_types={"inlet": "velocity-inlet", "outlet": "pressure-outlet"})
    # inlet flow area (plain channel cross-section at x = X_IN)
    i_in = 0
    a_in = float((np.diff(ys)[:, None] * np.diff(zs)[None, :])[zone[i_in] == Z["coolant"]].sum())
    # minimum free flow area across the fin region (for the Reynolds number)
    a_min = min(float((np.diff(ys)[:, None] * np.diff(zs)[None, :])[zone[i] == Z["coolant"]].sum())
                for i in range(nx) if abs(cx[i]) < FIN_X)
    cells = {n: int((zone == Z[n]).sum()) for n in names}
    print(opt, "mesh written", out, {k: info[k] for k in ("ncell", "nface", "nnode")}, flush=True)
    print(opt, "fluid cells", cells["coolant"], "fin cells", cells["fins"], "inlet area mm2", round(a_in, 2),
          "min free area mm2", round(a_min, 2), flush=True)
    print(opt, "face areas mm2:", {k: round(v, 1) for k, v in AREA.items()}, flush=True)
    meta = dict(option=opt, names=names, vol_mm3=vol, heat_W={k: heat.get(k, 0.0) for k in names},
                cells=cells, face_area_mm2=AREA, nx=nx, ny=ny, nz=nz, h_xy=H_XY, nz_channel=NZ_CH,
                inlet_area_mm2=a_in, min_free_area_mm2=a_min,
                geometry=dict(X_GAP=X_GAP, X_WALL=X_WALL, Y_GAP=Y_GAP, Y_WALL=Y_WALL, SKIRT=SKIRT,
                              Z_FLOOR0=Z_FLOOR0, Z_CH0=Z_CH0, Z_LID1=Z_LID1, CH_Y=CH_Y, X_IN=X_IN, X_OUT=X_OUT,
                              FIN_X=FIN_X, n_par_fins=len(PAR_FINS), n_pins=len(PINS)),
                x=[float(xs[0]), float(xs[-1])], y=[float(ys[0]), float(ys[-1])], z=[float(zs[0]), float(zs[-1])])
    json.dump(meta, open(os.path.splitext(out)[0] + "_meta.json", "w"), indent=1)
print("done", flush=True)
