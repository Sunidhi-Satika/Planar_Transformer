"""Write a rectilinear hexahedral grid with per-cell zone ids as an ASCII Fluent .msh.

Coordinates are in metres. zone array: int, 0 = no cell, >0 = cell-zone index
(1-based, index into zone_names). Boundary faces are split into named wall zones
by `bnd_rule`; every face shared by two kept cells (even of different zones) goes
into ONE interior zone, so zones touch with perfect thermal contact.
"""
import numpy as np


FACE_TYPE = {"wall": 3, "velocity-inlet": 10, "pressure-outlet": 5, "symmetry": 7}


def write_msh(path, xs, ys, zs, zone, zone_names, bnd_names=("adiabatic", "coldplate"),
              bnd_rule=None, flip=False, cell_types=None, bnd_types=None):
    """cell_types: {zone_name: 'fluid'|'solid'} (default solid).
    bnd_types: {bnd_name: 'wall'|'velocity-inlet'|'pressure-outlet'|'symmetry'} (default wall).
    A boundary id returned by bnd_rule for a face with cells on BOTH sides becomes a two-sided
    wall (Fluent makes the -shadow zone on read): use it for fluid/solid interfaces and for
    solid/solid contacts that carry a thin-wall resistance."""
    cell_types = cell_types or {}
    bnd_types = bnd_types or {}
    xs, ys, zs = (np.asarray(a, float) for a in (xs, ys, zs))
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
    zone = np.asarray(zone, np.int32)
    assert zone.shape == (nx, ny, nz)
    kept = zone > 0

    # ---- cell numbering sorted by zone (contiguous ranges per zone)
    kidx = np.argwhere(kept)                              # (N,3) ix,iy,iz
    kz = zone[kept]
    order = np.argsort(kz, kind="stable")
    cid = np.zeros(zone.shape, np.int64)                  # 1-based cell id
    flat = np.flatnonzero(kept.ravel())
    cid.ravel()[flat[order]] = np.arange(1, len(order) + 1)
    ncell = len(order)
    zcount = np.bincount(kz, minlength=len(zone_names) + 1)

    # ---- nodes: only those touched by kept cells
    P = np.zeros((nx + 2, ny + 2, nz + 2), bool)
    P[1:-1, 1:-1, 1:-1] = kept
    used = np.zeros((nx + 1, ny + 1, nz + 1), bool)
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                used |= P[dx:dx + nx + 1, dy:dy + ny + 1, dz:dz + nz + 1]
    nid = np.zeros(used.shape, np.int64)
    nid[used] = np.arange(1, used.sum() + 1)
    nnode = int(used.sum())
    ii, jj, kk = np.nonzero(used)
    coords = np.stack([xs[ii], ys[jj], zs[kk]], 1)

    # ---- faces
    CP = np.zeros((nx + 2, ny + 2, nz + 2), np.int64)
    CP[1:-1, 1:-1, 1:-1] = cid
    faces = []   # per direction: (n0,n1,n2,n3,c0,c1,bz)  bz: 0 interior, 1.. boundary index+1
    for d in range(3):
        sh = [nx, ny, nz]
        sh[d] += 1
        a = [slice(None)] * 3
        lo = list(a); hi = list(a)
        # cell on low side of face plane p: index p-1 ; high side: index p
        lo_sl = [slice(0, nx + 2 - 1 - (1 if i == d else 0) + (0)) for i in range(3)]
        # build via padded arrays
        slo = [slice(1, nx + 1), slice(1, ny + 1), slice(1, nz + 1)]
        shi = [slice(1, nx + 1), slice(1, ny + 1), slice(1, nz + 1)]
        slo[d] = slice(0, sh[d]); shi[d] = slice(1, sh[d] + 1)
        Lc = CP[tuple(slo)]
        Hc = CP[tuple(shi)]
        exists = (Lc > 0) | (Hc > 0)
        pi, pj, pk = np.nonzero(exists)
        L = Lc[exists]; H = Hc[exists]
        # four nodes of the face on plane index along d
        if d == 0:
            n = [nid[pi, pj, pk], nid[pi, pj + 1, pk], nid[pi, pj + 1, pk + 1], nid[pi, pj, pk + 1]]
        elif d == 1:
            n = [nid[pi, pj, pk], nid[pi, pj, pk + 1], nid[pi + 1, pj, pk + 1], nid[pi + 1, pj, pk]]
        else:
            n = [nid[pi, pj, pk], nid[pi + 1, pj, pk], nid[pi + 1, pj + 1, pk], nid[pi, pj + 1, pk]]
        # normals of the node orders above point +d (from low cell L to high cell H)
        both = (L > 0) & (H > 0)
        # c0 = low cell, c1 = high cell (0 for missing) when normal points low->high
        c0 = np.where(L > 0, L, H)
        c1 = np.where(both, H, 0)
        # boundary faces whose existing cell is the HIGH one have normal pointing INTO the cell:
        # reverse node order so the normal points out of c0.
        inward = (~both) & (L == 0)
        n0, n1, n2, n3 = n
        n1r = np.where(inward, n3, n1)
        n3r = np.where(inward, n1, n3)
        bz = np.zeros(len(L), np.int64)
        if bnd_rule is None:
            b = (~both)
            plane = (pi, pj, pk)[d]
            side_low = (L == 0)   # cell is on the high side -> face at the low end
            is_cold = b & (d == 2) & side_low & (plane == 0)
            bz = np.where(b, 1, 0)
            bz = np.where(is_cold, 2, bz)
        else:
            bz = bnd_rule(d, both, L, H, pi, pj, pk)
        faces.append((n0, n1r, n2, n3r, c0, c1, bz))

    F = [np.concatenate([f[i] for f in faces]) for i in range(7)]
    ordf = np.argsort(F[6], kind="stable")
    F = [a[ordf] for a in F]
    nface = len(ordf)
    bzs = F[6]
    zones_f = []
    start = 1
    for bzid in np.unique(bzs):
        cnt = int((bzs == bzid).sum())
        zones_f.append((int(bzid), start, start + cnt - 1))
        start += cnt

    if flip:
        F[1], F[3] = F[3].copy(), F[1].copy()

    # ---- write
    with open(path, "w", newline="\n") as fh:
        w = fh.write
        w('(0 "thermal planar transformer rectilinear mesh")\n(0 "dimension")\n(2 3)\n')
        w("(10 (0 1 %x 0 3))\n" % nnode)
        w("(10 (1 1 %x 1 3)(\n" % nnode)
        np.savetxt(fh, coords, fmt="%.9e")
        w("))\n")
        w("(12 (0 1 %x 0 0))\n" % ncell)
        first = 1
        zid_cell = {}
        zid = 2
        for z in range(1, len(zone_names) + 1):
            if zcount[z] == 0:
                continue
            last = first + int(zcount[z]) - 1
            # header type 1 for every zone (as in stage 1); the (45 ...) record sets fluid/solid
            w("(12 (%x %x %x 1 4))\n" % (zid, first, last))
            zid_cell[z] = zid
            zid += 1
            first = last + 1
        w("(13 (0 1 %x 0 0))\n" % nface)
        fz = {}
        for bzid, f0, f1 in zones_f:
            typ = 2 if bzid == 0 else FACE_TYPE[bnd_types.get(bnd_names[bzid - 1], "wall")]
            w("(13 (%x %x %x %x 4)(\n" % (zid, f0, f1, typ))
            sl = slice(f0 - 1, f1)
            arr = np.stack([F[0][sl], F[1][sl], F[2][sl], F[3][sl], F[4][sl], F[5][sl]], 1)
            np.savetxt(fh, arr, fmt="%x")
            w("))\n")
            fz[bzid] = zid
            zid += 1
        for z, zi in zid_cell.items():
            w("(45 (%d %s %s)())\n" % (zi, cell_types.get(zone_names[z - 1], "solid"), zone_names[z - 1]))
        for bzid, zi in fz.items():
            if bzid == 0:
                w("(45 (%d interior interior-all)())\n" % zi)
            else:
                w("(45 (%d %s %s)())\n" % (zi, bnd_types.get(bnd_names[bzid - 1], "wall"), bnd_names[bzid - 1]))
    return dict(nnode=nnode, ncell=ncell, nface=nface, zcount=zcount.tolist())
