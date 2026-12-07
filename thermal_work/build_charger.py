"""Stage 3 mesh: the whole charger on one shared aluminium cold plate with a series glycol channel.

usage: python build_charger.py <h_tr> <h_sw> <h_far> <nz_channel> <out_prefix> [plain,parallel,slug] [--rev]
  h_tr   in-plane cell size under the transformer core footprint and in the channel width (mm)
  h_sw   in-plane cell size (x) over the switch / rectifier pedestal (mm)
  h_far  in-plane cell size (x) elsewhere (entry/exit runs, inductors) (mm)
  options = switch-zone channel variant(s); --rev = coolant enters at the right (+x) end (order swapped)
writes <prefix>_<option>[_rev].msh + _meta.json.

Transformer + housing are exactly as build_housing.py (stage 2, parallel fins under the core). Everything
else is an ASSUMPTION (typical market values, not designed parts), all blocks with uniform heat:
  coolant path (flow +x): entry run -> PFC switch row -> LLC bridge row -> output rectifier row
                          -> PFC inductor -> transformer housing -> output choke -> exit run
  plate      : aluminium, x -200..100, |y| < 48.8, z -11.1..-5.1, channel z -11.1..-7.1, |y| < 32.5 (65 x 4 mm),
               one straight channel in series under everything; fluid-only runs x -230..-200 and 100..130.
  pedestal   : aluminium boss x -192..-98, |y| < 36, z -5.1..0 under the three switch rows.
  packages   : 12 discrete TO-247-class parts, each a copper block 20 (x) x 15 (y) x 2.25 mm on the pedestal
               (z 0..2.25), 4 per row at y = -24, -8, 8, 24.  PFC row x -186..-166: 4 x 12.5 W (50 W);
               LLC row x -160..-140: 4 x 5 W (20 W); rectifier row x -124..-104: 4 x 5 W (20 W).
               Interface: insulating pad 0.3 mm, k 3 W/mK (thin wall) -> 0.33 K/W per package.
  PFC inductor : 44 x 44 mm block x -94..-50, |y| < 22, z -5.1..0, 20 W, lumped k 10 W/mK.
  output choke : 36 x 36 mm block x 50..86, |y| < 18, z -5.1..0, 10 W, lumped k 10 W/mK.
               Magnetics interface: gap filler 0.5 mm, k 3 W/mK.  Block height is NOT real: only the
               base/plate temperature of a lumped inductor is meaningful (top adiabatic).
  EMI filter, bulk caps, control (~17 W): off the plate, not modelled.
  switch-zone option (x -192..-134, under the PFC and LLC rows):
     plain    : open channel
     parallel : the stage-2 fins (21 x 1 mm, 2 mm gaps, 4 mm high) along the flow
     slug     : copper insert replacing the aluminium from the channel roof to the pedestal top
                (x -192..-134, |y| < 36, z -7.1..0), plain channel below.
Voids are not meshed (adiabatic). Thin layers are thin-wall resistances on two-sided walls.
"""
import csv, json, sys, os
import numpy as np
import gmsh
from mshwriter import write_msh

HERE = os.path.dirname(os.path.abspath(__file__))
REL = os.path.join(HERE, "..", "thermal_handoff", "rel_20261128_v1")
args = [x for x in sys.argv[1:] if not x.startswith("--")]
REV = "--rev" in sys.argv
H_TR = float(args[0]) if len(args) > 0 else 1.0
H_SW = float(args[1]) if len(args) > 1 else 1.5
H_FAR = float(args[2]) if len(args) > 2 else 3.0
NZ_CH = int(args[3]) if len(args) > 3 else 8
PREFIX = args[4] if len(args) > 4 else os.path.join(HERE, "charger")
OPTIONS = args[5].split(",") if len(args) > 5 else ["plain", "parallel", "slug"]

# ------------------------------------------------------------------ transformer geometry (mm)
CORE_X, CORE_Y = 32.0, 25.4
Z_BASE0, Z_BASE1, Z_PLATE0, Z_PLATE1 = -5.1, 0.0, 5.1, 10.2
LEG_C, LEG_O0 = 5.1, 26.9
Z_GAP0 = 5.1 - 0.573
BOARD_X, BOARD_Y, Z_B0, Z_B1 = 38.0, 44.8, 0.21, 4.89
# ------------------------------------------------------------------ transformer housing (stage 2)
X_GAP, X_WALL = 39.0, 42.0
Y_GAP, Y_WALL = 45.8, 48.8
SKIRT = 3.0
Z_FLOOR0, Z_CH0, Z_LID1 = -7.1, -11.1, 13.2
CH_Y = 32.5
FIN_X = 32.0
PAR_FINS = [(-30.5 + 3 * j, -29.5 + 3 * j) for j in range(21)]
# ------------------------------------------------------------------ charger plate (assumptions)
XP0, XP1 = -200.0, 100.0
X_IN, X_OUT = XP0 - 30.0, XP1 + 30.0
PED = (-192.0, -98.0, 36.0)                     # pedestal x0, x1, |y|
SWZ = (-192.0, -134.0)                          # switch zone (fins / copper slug) x range
Z_PKG1 = 2.25
PKG_Y = (-24.0, -8.0, 8.0, 24.0)
PKG_HX, PKG_HY = 10.0, 7.5
ROWS = {"pfc": (-176.0, 12.5), "llc": (-150.0, 5.0), "rect": (-114.0, 5.0)}
PKGS = [("%s%d" % (r, i + 1), xc, yc, q) for r, (xc, q) in ROWS.items() for i, yc in enumerate(PKG_Y)]
INDS = [("l_pfc", (-94.0, -50.0), 22.0, 20.0), ("l_out", (50.0, 86.0), 18.0, 10.0)]
TIM = ("tim_pkg", 0.3, 3.0)                     # name, thickness mm, k
FILL_IND = ("fill_ind", 0.5, 3.0)
K_IND = 10.0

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
    for v in (CORE_Y, CORE_Y + SKIRT, CH_Y, BOARD_Y, Y_GAP, Y_WALL, PED[2]):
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
for a_, b_ in PAR_FINS:
    ky |= {a_, b_}
kx |= {X_IN, XP0, XP1, X_OUT, PED[0], PED[1], SWZ[0], SWZ[1]}
for _, xc, yc, _q in PKGS:
    kx |= {xc - PKG_HX, xc + PKG_HX}; ky |= {yc - PKG_HY, yc + PKG_HY}
for _, (x0, x1), hy, _q in INDS:
    kx |= {x0, x1}; ky |= {-hy, hy}
print("key lines x", len(kx), "y", len(ky), flush=True)


def h_x(x):
    if -CORE_X <= x <= CORE_X:
        return H_TR
    if PED[0] <= x <= PED[1]:
        return H_SW
    if -X_WALL <= x <= X_WALL:
        return max(H_TR, 1.0)
    return H_FAR


def h_y(y):
    return H_TR if abs(y) <= CH_Y else max(H_TR, 1.0)


def make_axis(keys, hfun):
    k = sorted(set(round(v, 3) for v in keys))
    kk = [k[0]]
    for v in k[1:]:
        if v - kk[-1] > 0.04:
            kk.append(v)
    out = [kk[0]]
    for a, b in zip(kk[:-1], kk[1:]):
        n = max(1, int(np.ceil((b - a) / hfun(0.5 * (a + b)) - 1e-6)))
        out += list(np.round(np.linspace(a, b, n + 1)[1:], 4))
    return np.array(out)


xs = make_axis([k for k in kx if X_IN <= k <= X_OUT], h_x)
ys = make_axis([k for k in ky if abs(k) <= Y_WALL], h_y)
need_x = [s_ * v for v in (CORE_X, CORE_X + SKIRT, BOARD_X, X_GAP, X_WALL) for s_ in (-1, 1)] + \
    [XP0, XP1, PED[0], PED[1], SWZ[0], SWZ[1]] + [xc + s_ * PKG_HX for _, xc, _, _ in PKGS for s_ in (-1, 1)] + \
    [e for _, xr, _, _ in INDS for e in xr]
need_y = [s_ * v for v in (CORE_Y, CORE_Y + SKIRT, CH_Y, BOARD_Y, Y_GAP, Y_WALL, PED[2]) for s_ in (-1, 1)] + \
    [e for f in PAR_FINS for e in f] + [yc + s_ * PKG_HY for _, _, yc, _ in PKGS for s_ in (-1, 1)] + \
    [s_ * hy for _, _, hy, _ in INDS for s_ in (-1, 1)]
lost = [("x", v) for v in need_x if np.min(np.abs(xs - v)) > 1e-6] + [("y", v) for v in need_y if np.min(np.abs(ys - v)) > 1e-6]
assert not lost, lost

zlist = []
zlist += list(np.round(np.linspace(Z_CH0, Z_FLOOR0, NZ_CH + 1), 4))
zlist += list(np.round(np.linspace(Z_FLOOR0, Z_BASE0, 5 if NZ_CH >= 8 else 3), 4))
zlist += list(np.round(np.linspace(Z_BASE0, Z_BASE1, 6), 4))
win = sorted(set([0.0] + [v for pair in layer_z.values() for v in pair] + [Z_B0, Z_B1, 5.1, Z_GAP0, 2.25, 2.85]))
zlist += [round(v, 4) for v in win if v > 0.0]
zlist += list(np.round(np.linspace(Z_PLATE0, Z_PLATE1, 6), 4))[1:]
zlist += list(np.round(np.linspace(Z_PLATE1, Z_LID1, 4), 4))[1:]
zs = np.array(sorted(set(round(v, 4) for v in zlist)))
assert np.min(np.abs(zs - Z_PKG1)) < 1e-6
nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
print("grid", nx, ny, nz, "box cells", nx * ny * nz, flush=True)

cx = 0.5 * (xs[1:] + xs[:-1]); cy = 0.5 * (ys[1:] + ys[:-1]); cz = 0.5 * (zs[1:] + zs[:-1])
CX, CY, CZ = np.meshgrid(cx, cy, cz, indexing="ij")
ax, ay = np.abs(CX), np.abs(CY)

TR_NAMES = ["core"] + [n.lower() for n in ring_names] + ["pcb_fr4", "potting", "air_gap"]
AL_NAMES = ["al_base", "al_wall", "al_lid", "fins", "cu_slug"]
COMP_NAMES = [p[0] for p in PKGS] + [i[0] for i in INDS]
names = TR_NAMES + AL_NAMES + COMP_NAMES + ["coolant"]
Z = {n: i + 1 for i, n in enumerate(names)}
GROUP = np.zeros(len(names) + 1, np.int8)                 # 1 transformer, 2 metal plate, 3 fluid, 4 component
for n in TR_NAMES:
    GROUP[Z[n]] = 1
for n in AL_NAMES:
    GROUP[Z[n]] = 2
for n in COMP_NAMES:
    GROUP[Z[n]] = 4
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


rm = {0: ring_mask(tag_of["P_L1_R0"], sum(layer_z["P_L1_R0"]) / 2, (-15.8, 15.8), (-34.6, 34.6)),
      1: ring_mask(tag_of["P_L1_R1"], sum(layer_z["P_L1_R1"]) / 2, (-24.2, 24.2), (-43.0, 43.0))}
for n in ring_names:
    z0, z1 = layer_z[n]
    zone[rm[int(n[-1])][:, :, None] & (CZ > z0) & (CZ < z1)] = Z[n.lower()]
pcb &= (zone == 0)
zone[pcb] = Z["pcb_fr4"]
zone[in_foot & win_z & (zone == 0)] = Z["potting"]

# ------------------------------------------------------------------ plate, housing, components
channel_box = (CZ > Z_CH0) & (CZ < Z_FLOOR0) & (ay < CH_Y) & (CX > X_IN) & (CX < X_OUT)
in_plate = (CX > XP0) & (CX < XP1) & (ay < Y_WALL)
free = zone == 0
zone[free & in_plate & ~channel_box & (CZ > Z_CH0) & (CZ < Z_BASE0)] = Z["al_base"]
zone[(zone == 0) & in_house & ~in_foot & (CZ > Z_BASE0) & (CZ < Z_B0)] = Z["al_base"]      # cradle + overhang pads
ring = in_house & ((ax > X_GAP) | (ay > Y_GAP))
zone[(zone == 0) & ring & (CZ > Z_B0) & (CZ < Z_PLATE1)] = Z["al_wall"]
skirt = (CZ > Z_PLATE0) & (CZ < Z_PLATE1) & ~in_foot & (ax < CORE_X + SKIRT) & (ay < CORE_Y + SKIRT)
lid = in_house & (CZ > Z_PLATE1) & (CZ < Z_LID1)
zone[(zone == 0) & (skirt | lid)] = Z["al_lid"]
ped = (CX > PED[0]) & (CX < PED[1]) & (ay < PED[2]) & (CZ > Z_BASE0) & (CZ < Z_BASE1)
zone[(zone == 0) & ped] = Z["al_base"]
for n, xc, yc, q in PKGS:
    m = (np.abs(CX - xc) < PKG_HX) & (np.abs(CY - yc) < PKG_HY) & (CZ > Z_BASE1) & (CZ < Z_PKG1)
    assert not np.any(m & (zone != 0)), n
    zone[m] = Z[n]
for n, (x0, x1), hy, q in INDS:
    m = (CX > x0) & (CX < x1) & (ay < hy) & (CZ > Z_BASE0) & (CZ < Z_BASE1)
    assert not np.any(m & (zone != 0)), n
    zone[m] = Z[n]
common_zone = zone.copy()

PAR_MASK = np.zeros_like(channel_box)
for a_, b_ in PAR_FINS:
    PAR_MASK |= (CY > a_) & (CY < b_)
PAR_MASK &= channel_box
sw_x = (CX > SWZ[0]) & (CX < SWZ[1])

GEO_AREA = {}
HEAT = dict({n.lower(): heat[n.lower()] for n in ring_names + ["Core"]})
HEAT.update({p[0]: p[3] for p in PKGS}); HEAT.update({i[0]: i[3] for i in INDS})
COMP_BND = ["if_" + c for c in COMP_NAMES]
BND = ("adiabatic", "inlet", "outlet", "wet", "pad_base", "pad_top", "fill_side", "fill_overhang", *COMP_BND)
ID = {n: i + 1 for i, n in enumerate(BND)}
COMP_ID = np.zeros(len(names) + 1, np.int64)
for c in COMP_NAMES:
    COMP_ID[Z[c]] = ID["if_" + c]
X_INLET, X_OUTLET = (X_OUT, X_IN) if REV else (X_IN, X_OUT)


def bnd_rule_factory(zone, AREA):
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
            bz[one & fl & np.isclose(plane, X_INLET)] = ID["inlet"]
            bz[one & fl & np.isclose(plane, X_OUTLET)] = ID["outlet"]
        pair = both & (gl != gh)
        bad = pair & (((gl == 3) & ((gh == 1) | (gh == 4))) | ((gh == 3) & ((gl == 1) | (gl == 4))) |
                      ((gl == 1) & (gh == 4)) | ((gl == 4) & (gh == 1)))
        assert not np.any(bad), "unexpected contact (fluid/transformer/component)"
        assert not np.any(both & (gl == 4) & (gh == 4) & (zl != zh)), "components touch each other"
        bz[pair & ((gl == 3) | (gh == 3))] = ID["wet"]
        ta = pair & (((gl == 1) & (gh == 2)) | ((gl == 2) & (gh == 1)))
        if d == 2:
            bz[ta & np.isclose(plane, Z_BASE0)] = ID["pad_base"]
            bz[ta & np.isclose(plane, Z_PLATE1)] = ID["pad_top"]
            bz[ta & np.isclose(plane, Z_B0)] = ID["fill_overhang"]
            assert not np.any(ta & ~(np.isclose(plane, Z_BASE0) | np.isclose(plane, Z_PLATE1) | np.isclose(plane, Z_B0)))
        else:
            bz[ta] = ID["fill_side"]
        ca = pair & (((gl == 4) & (gh == 2)) | ((gl == 2) & (gh == 4)))
        bz[ca] = COMP_ID[np.where(gl == 4, zl, zh)[ca]]
        dd = (np.diff(xs), np.diff(ys), np.diff(zs))
        o1, o2 = [k for k in range(3) if k != d]
        area = dd[o1][(pi, pj, pk)[o1]] * dd[o2][(pi, pj, pk)[o2]]
        for n, i in ID.items():
            AREA[n] = AREA.get(n, 0.0) + float(area[bz == i].sum())
        return bz
    return rule


dx = np.diff(xs)[:, None, None]; dy = np.diff(ys)[None, :, None]; dz = np.diff(zs)[None, None, :]
CV = dx * dy * dz
print("heat on plate W", round(sum(HEAT.values()), 3), flush=True)
for opt in OPTIONS:
    zone = common_zone.copy()
    fins = PAR_MASK & (ax < FIN_X)                                    # transformer fins (stage-2 choice)
    if opt == "parallel":
        fins |= PAR_MASK & sw_x
    zone[fins & (zone == 0)] = Z["fins"]
    if opt == "slug":
        slug = sw_x & (ay < PED[2]) & (CZ > Z_FLOOR0) & (CZ < Z_BASE1)
        assert np.all(np.isin(zone[slug], [Z["al_base"]])), "slug overlaps"
        zone[slug] = Z["cu_slug"]
    zone[channel_box & (zone == 0)] = Z["coolant"]
    vol = {n: float(CV[zone == Z[n]].sum()) for n in names}
    AREA = {}
    rule = bnd_rule_factory(zone, AREA)
    tag = opt + ("_rev" if REV else "")
    out = "%s_%s.msh" % (PREFIX, tag)
    info = write_msh(out, xs / 1000, ys / 1000, zs / 1000, zone, names, bnd_names=BND, bnd_rule=rule, flip=True,
                     cell_types={"coolant": "fluid"},
                     bnd_types={"inlet": "velocity-inlet", "outlet": "pressure-outlet"})
    i_in = 0 if not REV else nx - 1
    a_in = float((np.diff(ys)[:, None] * np.diff(zs)[None, :])[zone[i_in] == Z["coolant"]].sum())
    cells = {n: int((zone == Z[n]).sum()) for n in names}
    print(tag, "mesh written", out, {k: info[k] for k in ("ncell", "nface", "nnode")}, flush=True)
    print(tag, "fluid cells", cells["coolant"], "inlet area mm2", round(a_in, 2), flush=True)
    print(tag, "face areas mm2:", {k: round(v, 1) for k, v in AREA.items() if v > 0}, flush=True)
    material = {}
    for n in names:
        material[n] = ("ferrite_3c97" if n == "core" else "fr4" if n == "pcb_fr4" else "potting" if n == "potting"
                       else "still_air" if n == "air_gap" else "aluminium" if n in ("al_base", "al_wall", "al_lid", "fins")
                       else "copper_slug" if n == "cu_slug" else "copper" if n[:2] in ("p_", "s_") or n in [p[0] for p in PKGS]
                       else "magnetic_lumped" if n in [i[0] for i in INDS] else "fluid")
    meta = dict(option=opt, rev=REV, names=names, vol_mm3=vol, heat_W={k: HEAT.get(k, 0.0) for k in names},
                cells=cells, face_area_mm2=AREA, nx=nx, ny=ny, nz=nz, h=dict(tr=H_TR, sw=H_SW, far=H_FAR),
                nz_channel=NZ_CH, inlet_area_mm2=a_in, min_free_area_mm2=a_in, material=material,
                extra_solids={"magnetic_lumped": [K_IND, 5000.0, 600.0], "copper_slug": [390.0, 8960.0, 385.0]},
                layers={"if_" + p[0]: [TIM[0], TIM[1], TIM[2]] for p in PKGS} | {"if_" + i[0]: list(FILL_IND) for i in INDS},
                groups=dict(transformer=TR_NAMES, packages=[p[0] for p in PKGS], inductors=[i[0] for i in INDS]),
                rows={r: [p[0] for p in PKGS if p[0].startswith(r)] for r in ROWS},
                geometry=dict(XP0=XP0, XP1=XP1, X_IN=X_IN, X_OUT=X_OUT, PED=PED, SWZ=SWZ, CH_Y=CH_Y,
                              Z_FLOOR0=Z_FLOOR0, Z_CH0=Z_CH0, PKG=[2 * PKG_HX, 2 * PKG_HY, Z_PKG1],
                              PKGS=PKGS, INDS=INDS, TIM=TIM, FILL_IND=FILL_IND, K_IND=K_IND),
                x=[float(xs[0]), float(xs[-1])], y=[float(ys[0]), float(ys[-1])], z=[float(zs[0]), float(zs[-1])])
    json.dump(meta, open(os.path.splitext(out)[0] + "_meta.json", "w"), indent=1)
print("done", flush=True)
