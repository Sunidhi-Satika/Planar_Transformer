"""Heat-path variants for the planar transformer (Fluent 24.1, pyfluent 0.27 venv).

Needs a mesh built with the named boundary zones (build_mesh.py, BND_NAMES):
  coldplate (core underside) | side_low / side_up (core sides, z<=0 / z>0) | overhang (board underside
  outside the core footprint) | top (ferrite plate top).  Everything not enabled is adiabatic.

usage: python run_variant.py <mesh.msh> <tag> [options]
  --T 65            coolant / cold-plate temperature, C
  --hs 1.0          heat scale
  --pad 0.75 --padk 3        gap pad under the core (coldplate)
  --fill 0.5 --fillk 3       gap filler on sides and overhang pads
  --sides none|low|all       core side contact (low = base level only, all = full height)
  --overhang 0|1             board underside clamped to raised pads
  --top 0|1                  lid over the ferrite plate (pad thickness/k = --pad/--padk)
  --lidrise 5       lid temperature above coolant, C (lid reaches the plate through a housing wall)
  --potting potting|air
Outputs: <tag>.cas.h5/.dat.h5, <tag>_zones.csv, <tag>_summary.json (incl. heat leaving through each path)
"""
import argparse, os, json, time, csv
import ansys.fluent.core as pyfluent

ap = argparse.ArgumentParser()
ap.add_argument("mesh"); ap.add_argument("tag")
ap.add_argument("--T", type=float, default=65.0)
ap.add_argument("--hs", type=float, default=1.0)
ap.add_argument("--pad", type=float, default=0.75)
ap.add_argument("--padk", type=float, default=3.0)
ap.add_argument("--fill", type=float, default=0.5)
ap.add_argument("--fillk", type=float, default=3.0)
ap.add_argument("--sides", default="none", choices=["none", "low", "all"])
ap.add_argument("--overhang", type=int, default=0)
ap.add_argument("--top", type=int, default=0)
ap.add_argument("--lidrise", type=float, default=5.0)
ap.add_argument("--potting", default="potting", choices=["potting", "air"])
a = ap.parse_args()
tag, mesh = a.tag, a.mesh
meta = json.load(open(os.path.splitext(mesh)[0] + "_meta.json"))
K0 = 273.15


def log(*x):
    print(*x, flush=True)


s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4,
                           ui_mode="no_gui", product_version="24.1.0", start_timeout=240,
                           cleanup_on_exit=True)
s.transcript.start(tag + ".trn", write_to_stdout=False)
st = s.settings
log("read mesh", mesh)
s.tui.file.read_case('"%s"' % mesh.replace("\\", "/"))
s.tui.define.models.energy("yes", "no", "no", "no", "no")

MAT = {
    "copper": (390.0, 8960.0, 385.0),
    "ferrite_3c97": (4.0, 4800.0, 750.0),
    "fr4": (0.3, 1850.0, 1100.0),
    "potting": (1.5, 1800.0, 1000.0),
    "air": (0.026, 1.1, 1005.0),
    "gap_pad": (a.padk, 2500.0, 1000.0),
    "gap_filler": (a.fillk, 2500.0, 1000.0),
}
for n, (k, rho, cp) in MAT.items():
    m = st.setup.materials.solid.create(n)
    m.thermal_conductivity = {"option": "constant", "value": k}
    m.density = {"option": "constant", "value": rho}
    m.specific_heat = {"option": "constant", "value": cp}

zones = meta["names"]
for n in zones:
    z = st.setup.cell_zone_conditions.solid[n]
    z.material = ("ferrite_3c97" if n == "core" else "fr4" if n == "pcb_fr4" else a.potting if n == "potting"
                  else "air" if n == "air_gap" else "copper")
    vol_m3 = meta["vol_mm3"][n] * 1e-9
    q = a.hs * meta["heat_W"][n] / vol_m3 if vol_m3 > 0 and meta["heat_W"][n] > 0 else 0.0
    if q > 0:
        z.source_terms.sources = True
        z.source_terms.source_terms["energy"] = [{"option": "value", "value": q}]
log("sources set; total W =", round(a.hs * sum(meta["heat_W"][n] for n in zones), 4))

# ---------------- boundary conditions: name -> (enabled, T_C, material, thickness_mm)
cool = {
    "coldplate": (True, a.T, "gap_pad", a.pad),
    "side_low": (a.sides in ("low", "all"), a.T, "gap_filler", a.fill),
    "side_up": (a.sides == "all", a.T, "gap_filler", a.fill),
    "overhang": (bool(a.overhang), a.T, "gap_filler", a.fill),
    "top": (bool(a.top), a.T + a.lidrise, "gap_pad", a.pad),
}
walls = st.setup.boundary_conditions.wall
present = list(walls.get_object_names())
log("wall zones in mesh:", present)
active = []
for w in present:
    ww = walls[w]
    # Fluent splits a wall zone by adjacent cell zone on read (e.g. overhang -> overhang, overhang:103,
    # overhang:104 on the S_L12 copper), so match on the base name.
    on, T, mat, t_mm = cool.get(w.split(":")[0], (False, 0, "", 0))
    if on:
        ww.thermal.thermal_bc = "Temperature"
        ww.thermal.t = {"option": "value", "value": T + K0}
        ww.thermal.material = mat
        ww.thermal.wall_thickness = {"option": "value", "value": t_mm * 1e-3}
        active.append(w)
    else:
        ww.thermal.thermal_bc = "Heat Flux"
        ww.thermal.q = {"option": "value", "value": 0.0}
log("cooled walls:", active)

try:
    st.solution.monitor.residual.equations["energy"].absolute_criteria = 1e-15
except Exception as e:
    log("residual criteria not set:", str(e)[:120])

rd = st.solution.report_definitions
for nm, rt in (("t_max", "volume-max"), ("t_min", "volume-min"), ("t_avg", "volume-average")):
    d = rd.volume.create(nm)
    d.report_type = rt
    d.field = "temperature"
    d.cell_zones = zones
    d.per_zone = True
s.tui.solve.initialize.initialize_flow()


def stats():
    out = {}
    for d in rd.compute(report_defs=["t_max", "t_min", "t_avg"]):
        out.update(d)
    return out


def gmax(r):
    return max(v[0] for k, v in r.items() if k.startswith("t_max("))


t0 = time.time(); prev = None
for chunk in range(1, 60):
    s.tui.solve.iterate(100)
    cur = gmax(stats())
    log("chunk", chunk, "Tmax_C", round(cur - K0, 4), "elapsed", round(time.time() - t0), "s")
    if prev is not None and abs(cur - prev) < 0.002 and chunk >= 3:
        break
    prev = cur
log("solve done")

# heat leaving through each wall. Fluent's flux report adds the domain-wide user source to the
# plain key (baseline: 'q_cold' ~ 0, '(User Energy Source)' 31.2, '(without-sources)' -31.2), so
# the wall heat flow is the '(without-sources)' entry; sign flipped so positive = heat leaving.
flows, flows_raw = {}, {}
for w in present:
    nm = "q_" + w.replace("-", "_")
    try:
        h = rd.flux.create(nm)
        h.report_type = "flux-heattransfer"
        h.boundaries = [w]
        res = {}
        for d in rd.compute(report_defs=[nm]):
            res.update(d)
        flows_raw[w] = res
        key = [k for k in res if "without-sources" in k]
        flows[w] = -res[key[0]][0] if key else -res[nm][0]
    except Exception as e:
        flows_raw[w] = "failed: " + str(e)[:150]
log("flows raw:", flows_raw)
log("heat out per wall W:", {k: round(v, 4) for k, v in flows.items()})
q_in = a.hs * sum(meta["heat_W"][n] for n in zones)
q_out = sum(flows[w] for w in active if w in flows)
paths = {}
for w, v in flows.items():
    paths[w.split(":")[0]] = paths.get(w.split(":")[0], 0.0) + v
log("heat out per path W:", {k: round(v, 4) for k, v in paths.items()})
log("heat in %.4f W, out through cooled walls %.4f W, imbalance %.2e W" % (q_in, q_out, q_in - q_out))

r = stats()
rows = [[n, r["t_max(%s)" % n][0] - K0, r["t_avg(%s)" % n][0] - K0, r["t_min(%s)" % n][0] - K0,
         meta["vol_mm3"][n], meta["heat_W"][n] * a.hs] for n in zones]
with open(tag + "_zones.csv", "w", newline="") as fh:
    wr = csv.writer(fh)
    wr.writerow(["zone", "T_max_C", "T_mean_C", "T_min_C", "volume_mm3", "heat_W"])
    for row in rows:
        wr.writerow([row[0]] + [round(x, 3) for x in row[1:]])
summary = dict(tag=tag, mesh=mesh, args=vars(a), cooled_walls=active, Tmax_C=gmax(r) - K0,
               core_Tmax_C=r["t_max(core)"][0] - K0,
               copper_Tmax_C=max(v[0] for k, v in r.items() if k.startswith("t_max(") and k[6:-1][:2] in ("p_", "s_")) - K0,
               fr4_Tmax_C=r["t_max(pcb_fr4)"][0] - K0, heat_in_W=q_in, heat_out_W=q_out,
               flows_W=flows, paths_W=paths, flows_raw=str(flows_raw),
               cells=sum(meta["cells"].values()))
json.dump(summary, open(tag + "_summary.json", "w"), indent=1)
log("SUMMARY", json.dumps(summary))
s.tui.file.write_case_data('"%s.cas.h5"' % tag)
log("saved", tag + ".cas.h5")
# s.exit() alone left fluent.exe/cx2410 running after os._exit (v1, v2 and the baseline all left
# orphans); an orphan keeps the parent's stdout pipe open and hangs the batch. Kill the tree by PID.
import psutil
cp = s._fluent_connection.connection_properties
pids = [p for p in (cp.cortex_pid, cp.fluent_host_pid) if p]
try:
    pids.append(psutil.Process(cp.cortex_pid).ppid())       # fluent.exe launcher
except Exception:
    pass
# Collect the whole tree BEFORE s.exit(): once a parent dies, Windows does not re-parent, so
# children() can no longer reach mpiexec/hydra_pmi_proxy, which then hold the pipe open (v4 hang).
procs = []
for pid in pids:
    try:
        pr = psutil.Process(pid)
        if pr.name().lower().startswith(("cx", "fl", "fluent")):
            procs += pr.children(recursive=True) + [pr]
    except Exception:
        pass
try:
    s.exit()
except Exception:
    pass
# Also sweep Fluent/MPI processes started after this script (catches anything missed above).
t_start = psutil.Process().create_time()
for pr in psutil.process_iter(["name", "create_time"]):
    try:
        n = (pr.info["name"] or "").lower()
        if pr.info["create_time"] >= t_start and n.startswith(("mpiexec", "hydra_pmi", "fl_mpi", "fl24", "fluent", "cx24")):
            procs.append(pr)
    except Exception:
        pass
for pr in procs:
    try:
        pr.kill()
    except Exception:
        pass
log("fluent processes stopped:", sorted({p.pid for p in procs}))
os._exit(0)
