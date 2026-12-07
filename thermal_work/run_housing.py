"""Stage 2: transformer in an aluminium housing with a glycol-water channel (Fluent 24.1, pyfluent 0.27 venv).

Mesh from build_housing.py (<prefix>_<option>.msh + _meta.json). Steady, laminar, constant properties,
so the flow does not depend on temperature: the flow is solved first, then frozen, and the energy
equation alone is iterated to convergence.

usage: python run_housing.py <mesh.msh> <tag> [options]
  --T 65          coolant inlet temperature, C
  --hs 1.0        heat scale
  --lpm 3.0       coolant flow, L/min
  --mu 1.2e-3     coolant viscosity, Pa.s (50/50 EG-water: ~1.2e-3 at 65 C, ~0.85e-3 at 85 C)
  --rho 1070 --cp 3300 --kf 0.4   coolant density, specific heat, conductivity
  --alk 150       aluminium conductivity, W/mK (A356-T6 cast / 6063 class)
  --pad 0.75 --padk 3     gap pad under the core and on the ferrite plate top
  --fill 0.5 --fillk 3    gap filler on the core sides and under the board overhang
Thin layers are thin-wall resistances on the two-sided contact walls (as in stage 1).
"""
import argparse, os, json, time, csv
import ansys.fluent.core as pyfluent

ap = argparse.ArgumentParser()
ap.add_argument("mesh"); ap.add_argument("tag")
ap.add_argument("--T", type=float, default=65.0)
ap.add_argument("--hs", type=float, default=1.0)
ap.add_argument("--lpm", type=float, default=3.0)
ap.add_argument("--mu", type=float, default=1.2e-3)
ap.add_argument("--rho", type=float, default=1070.0)
ap.add_argument("--cp", type=float, default=3300.0)
ap.add_argument("--kf", type=float, default=0.4)
ap.add_argument("--alk", type=float, default=150.0)
ap.add_argument("--pad", type=float, default=0.75)
ap.add_argument("--padk", type=float, default=3.0)
ap.add_argument("--fill", type=float, default=0.5)
ap.add_argument("--fillk", type=float, default=3.0)
a = ap.parse_args()
tag, mesh = a.tag, a.mesh
meta = json.load(open(os.path.splitext(mesh)[0] + "_meta.json"))
K0 = 273.15
Q_IN = a.hs * sum(meta["heat_W"].values())
mdot = a.lpm / 60e3 * a.rho
A_in = meta["inlet_area_mm2"] * 1e-6
U_in = a.lpm / 60e3 / A_in


def log(*x):
    print(*x, flush=True)


def setv(obj, v):
    """pyfluent 0.27 quantities are sometimes {option, value} dicts, sometimes plain reals."""
    try:
        obj.set_state({"option": "value", "value": v})
    except Exception:
        obj.set_state(v)


log("Q_in W", round(Q_IN, 4), "mdot kg/s", round(mdot, 5), "U_in m/s", round(U_in, 4),
    "expected coolant rise K", round(Q_IN / (mdot * a.cp), 4))

s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4,
                           ui_mode="no_gui", product_version="24.1.0", start_timeout=240,
                           cleanup_on_exit=True)
s.transcript.start(tag + ".trn", write_to_stdout=False)
st = s.settings
log("read mesh", mesh)
s.tui.file.read_case('"%s"' % mesh.replace("\\", "/"))
s.tui.define.models.energy("yes", "no", "no", "no", "no")
st.setup.models.viscous.model = "laminar"

SOLID = {
    "copper": (390.0, 8960.0, 385.0),
    "ferrite_3c97": (4.0, 4800.0, 750.0),
    "fr4": (0.3, 1850.0, 1100.0),
    "potting": (1.5, 1800.0, 1000.0),
    "still_air": (0.026, 1.1, 1005.0),
    "aluminium": (a.alk, 2680.0, 900.0),
    "gap_pad": (a.padk, 2500.0, 1000.0),
    "gap_filler": (a.fillk, 2500.0, 1000.0),
}
for n, (k, rho, cp) in SOLID.items():
    m = st.setup.materials.solid.create(n)
    m.thermal_conductivity = {"option": "constant", "value": k}
    m.density = {"option": "constant", "value": rho}
    m.specific_heat = {"option": "constant", "value": cp}
# fluid create() fails in pyfluent 0.27 / Fluent 24.1 (CAR: not a pair): overwrite the default fluid
# material "air" with the 50/50 EG-water properties instead (the name stays "air" in the case file).
g = st.setup.materials.fluid["air"]
g.density = {"option": "constant", "value": a.rho}
g.viscosity = {"option": "constant", "value": a.mu}
g.specific_heat = {"option": "constant", "value": a.cp}
g.thermal_conductivity = {"option": "constant", "value": a.kf}
st.setup.cell_zone_conditions.fluid["coolant"].material = "air"
log("coolant material:", g())

zones = meta["names"]
solids = [n for n in zones if n != "coolant" and meta["cells"][n] > 0]
for n in solids:
    z = st.setup.cell_zone_conditions.solid[n]
    z.material = ("ferrite_3c97" if n == "core" else "fr4" if n == "pcb_fr4" else "potting" if n == "potting"
                  else "still_air" if n == "air_gap" else "aluminium" if n in ("al_base", "al_wall", "al_lid", "fins")
                  else "copper")
    vol_m3 = meta["vol_mm3"][n] * 1e-9
    q = a.hs * meta["heat_W"][n] / vol_m3 if meta["heat_W"][n] > 0 else 0.0
    if q > 0:
        z.source_terms.sources = True
        z.source_terms.source_terms["energy"] = [{"option": "value", "value": q}]
log("materials and sources set")

# ---------------- boundaries
bc = st.setup.boundary_conditions
vi = bc.velocity_inlet["inlet"]
setv(vi.momentum.velocity, U_in)
setv(vi.thermal.t, a.T + K0)
po = bc.pressure_outlet["outlet"]
setv(po.momentum.gauge_pressure, 0.0)
# backflow (if any) enters at the expected outlet temperature, not the inlet temperature
setv(po.thermal.t0, a.T + Q_IN / (mdot * a.cp) + K0)
LAYER = {"pad_base": ("gap_pad", a.pad), "pad_top": ("gap_pad", a.pad),
         "fill_side": ("gap_filler", a.fill), "fill_overhang": ("gap_filler", a.fill)}
walls = bc.wall
present = list(walls.get_object_names())


def base(w):
    return w.split(":")[0].replace("-shadow", "")


log("wall zones:", present)
for w in present:
    b = base(w)
    th = walls[w].thermal
    if b == "adiabatic":
        th.thermal_bc = "Heat Flux"
        setv(th.q, 0.0)
    elif b in LAYER and not w.endswith("-shadow"):
        th.material = LAYER[b][0]
        setv(th.wall_thickness, LAYER[b][1] * 1e-3)
for w in present:
    if base(w) in LAYER:
        th = walls[w].thermal
        log("  ", w, "bc", th.thermal_bc(), "mat", th.material(), "t", th.wall_thickness())

st.solution.methods.p_v_coupling.flow_scheme = "Coupled"
try:
    for eq in st.solution.monitor.residual.equations.get_object_names():
        st.solution.monitor.residual.equations[eq].absolute_criteria = 1e-15
except Exception as e:
    log("residual criteria not set:", str(e)[:150])

rd = st.solution.report_definitions
for nm, rt in (("t_max", "volume-max"), ("t_min", "volume-min"), ("t_avg", "volume-average")):
    d = rd.volume.create(nm)
    d.report_type = rt
    d.field = "temperature"
    d.cell_zones = [n for n in zones if meta["cells"][n] > 0]
    d.per_zone = True


def surf_report(nm, rtype, field, surfs):
    d = rd.surface.create(nm)
    d.report_type = rtype
    if field:
        d.field = field
    d.surface_names = surfs
    return nm


surf_report("p_in", "surface-areaavg", "pressure", ["inlet"])
surf_report("pt_in", "surface-areaavg", "total-pressure", ["inlet"])
surf_report("pt_out", "surface-areaavg", "total-pressure", ["outlet"])
surf_report("tb_in", "surface-massavg", "temperature", ["inlet"])
surf_report("tb_out", "surface-massavg", "temperature", ["outlet"])
wet = [w for w in present if base(w) == "wet"]
surf_report("t_wet", "surface-areaavg", "temperature", wet)
m = rd.flux.create("m_out"); m.report_type = "flux-massflow"; m.boundaries = ["outlet"]
m = rd.flux.create("m_in"); m.report_type = "flux-massflow"; m.boundaries = ["inlet"]


def comp(names):
    out = {}
    for d in rd.compute(report_defs=names):
        out.update(d)
    return out


def first(res, nm):
    v = res[nm]
    return v[0] if isinstance(v, (list, tuple)) else v


def gmax(r):
    return max(v[0] for k, v in r.items() if k.startswith("t_max(") and k[6:-1] in solids)


s.tui.solve.initialize.compute_defaults.velocity_inlet("inlet")
s.tui.solve.initialize.initialize_flow()

# ---------------- 1) flow only
t0 = time.time()
st.solution.controls.equations = {"flow": True, "temperature": False}
prev = None
for chunk in range(1, 61):
    s.tui.solve.iterate(50)
    r = comp(["p_in", "m_in", "m_out"])
    dp = first(r, "p_in"); mi = first(r, "m_in"); mo = first(r, "m_out")
    log("flow chunk", chunk, "p_in Pa", round(dp, 4), "m_in", round(mi, 7), "mass imbalance", "%.2e" % ((mi + mo) / mi),
        "elapsed", round(time.time() - t0), "s")
    if prev is not None and abs(dp - prev) < 1e-4 * max(abs(dp), 1e-9) and abs(mi + mo) < 1e-6 * abs(mi):
        break
    prev = dp
log("flow done")

# ---------------- 2) energy only on the frozen flow
st.solution.controls.equations = {"flow": False, "temperature": True}
prev = None
for chunk in range(1, 80):
    s.tui.solve.iterate(100)
    cur = gmax(comp(["t_max"]))
    log("energy chunk", chunk, "Tmax_C", round(cur - K0, 4), "elapsed", round(time.time() - t0), "s")
    if prev is not None and abs(cur - prev) < 0.002 and chunk >= 3:
        break
    prev = cur
log("energy done")

# ---------------- results
flows, flows_raw = {}, {}
for w in present + ["inlet", "outlet"]:
    nm = "q_" + w.replace("-", "_").replace(":", "_")
    try:
        h = rd.flux.create(nm)
        h.report_type = "flux-heattransfer"
        h.boundaries = [w]
        res = comp([nm])
        flows_raw[w] = res
        key = [k for k in res if "without-sources" in k]
        flows[w] = res[key[0]][0] if key else first(res, nm)
    except Exception as e:
        flows_raw[w] = "failed: " + str(e)[:150]
paths = {}
for w, v in flows.items():
    paths[base(w) + ("-shadow" if w.endswith("-shadow") else "")] = paths.get(
        base(w) + ("-shadow" if w.endswith("-shadow") else ""), 0.0) + v
log("heat flow per wall (Fluent sign, + into domain):", {k: round(v, 4) for k, v in paths.items()})

# Fluent splits a wall zone into pieces by adjacent cell zone, and the "primary" side of each piece
# may face either way, so signed sums cancel: the heat through a layer = sum of |Q| over non-shadow pieces.
mag = {}
for w, v in flows.items():
    if w in ("inlet", "outlet") or w.endswith("-shadow"):
        continue
    mag[base(w)] = mag.get(base(w), 0.0) + abs(v)
log("heat through each wall/layer (|Q| summed over pieces) W:", {k: round(v, 4) for k, v in mag.items()})

# thin-layer check per piece: area-average temperature on both faces -> k_implied = Q t / (A dT) = k
layer_chk = {}
for b, (mat, t_mm) in LAYER.items():
    kk = a.padk if mat == "gap_pad" else a.fillk
    for w in [w for w in present if base(w) == b and not w.endswith("-shadow")]:
        if w + "-shadow" not in present:
            continue
        tg = w.replace(":", "_")
        na = surf_report("ta_" + tg, "surface-areaavg", "temperature", [w])
        nb = surf_report("tb_" + tg, "surface-areaavg", "temperature", [w + "-shadow"])
        nA = surf_report("ar_" + tg, "surface-area", None, [w])
        r = comp([na, nb, nA])
        dT, A = first(r, na) - first(r, nb), first(r, nA)
        q = abs(flows.get(w, 0.0))
        layer_chk[w] = dict(Q_W=q, dT_K=dT, A_mm2=A * 1e6,
                            k_implied=q * t_mm * 1e-3 / (A * abs(dT)) if abs(dT) > 1e-9 else None, k_set=kk)
log("thin-layer check:", layer_chk)

r = comp(["t_max", "t_min", "t_avg", "p_in", "pt_in", "pt_out", "tb_in", "tb_out", "t_wet", "m_in", "m_out"])
tb_in, tb_out = first(r, "tb_in") - K0, first(r, "tb_out") - K0
m_in = first(r, "m_in")
q_enth = m_in * a.cp * (tb_out - tb_in)
q_flux_io = -(flows.get("inlet", 0.0) + flows.get("outlet", 0.0))
q_wet = mag.get("wet", 0.0)
t_wet = first(r, "t_wet") - K0
t_bulk = 0.5 * (tb_in + tb_out)
A_wet = meta["face_area_mm2"]["wet"] * 1e-6
cu = [n for n in solids if n[:2] in ("p_", "s_")]
cu_max = max(r["t_max(%s)" % n][0] for n in cu) - K0
core_max = r["t_max(core)"][0] - K0
dp = first(r, "pt_in") - first(r, "pt_out")
nu = a.mu / a.rho
Dh_plain = 4 * A_in / (2 * (2 * meta["geometry"]["CH_Y"] + (meta["geometry"]["Z_FLOOR0"] - meta["geometry"]["Z_CH0"])) * 1e-3)
Re_plain = U_in * Dh_plain / nu
summary = dict(
    tag=tag, mesh=mesh, option=meta["option"], args=vars(a), cells=sum(meta["cells"].values()),
    Tmax_C=gmax(r) - K0, core_Tmax_C=core_max, copper_Tmax_C=cu_max,
    fr4_Tmax_C=r["t_max(pcb_fr4)"][0] - K0,
    lid_Tmax_C=r["t_max(al_lid)"][0] - K0, lid_Tavg_C=r["t_avg(al_lid)"][0] - K0, lid_Tmin_C=r["t_min(al_lid)"][0] - K0,
    base_Tmax_C=r["t_max(al_base)"][0] - K0, base_Tavg_C=r["t_avg(al_base)"][0] - K0,
    wall_Tavg_C=r["t_avg(al_wall)"][0] - K0,
    R_core_KpW=(core_max - a.T) / Q_IN, R_cu_KpW=(cu_max - a.T) / Q_IN,
    Q_in_W=Q_IN, Q_enthalpy_W=q_enth, Q_flux_inlet_outlet_W=q_flux_io, Q_wet_W=q_wet,
    balance_err_W=Q_IN - q_enth,
    Tb_in_C=tb_in, Tb_out_C=tb_out, dT_coolant_K=tb_out - tb_in,
    T_wet_avg_C=t_wet, R_film_KpW=(t_wet - t_bulk) / q_wet if q_wet > 0 else None,
    h_eff_Wm2K=q_wet / (A_wet * (t_wet - t_bulk)) if q_wet > 0 else None, A_wet_mm2=A_wet * 1e6,
    dp_total_Pa=dp, p_in_static_Pa=first(r, "p_in"), mdot_kgps=m_in, U_in_mps=U_in,
    Re_plain_channel=Re_plain, Dh_plain_mm=Dh_plain * 1e3,
    min_free_area_mm2=meta["min_free_area_mm2"],
    U_max_free_mps=a.lpm / 60e3 / (meta["min_free_area_mm2"] * 1e-6),
    paths_W=mag, paths_signed_W=paths, layer_check=layer_chk, flows_raw=str(flows_raw))
with open(tag + "_zones.csv", "w", newline="") as fh:
    wr = csv.writer(fh)
    wr.writerow(["zone", "T_max_C", "T_mean_C", "T_min_C", "volume_mm3", "heat_W"])
    for n in zones:
        if meta["cells"][n] == 0:
            continue
        wr.writerow([n] + [round(x, 3) for x in (r["t_max(%s)" % n][0] - K0, r["t_avg(%s)" % n][0] - K0,
                                                  r["t_min(%s)" % n][0] - K0, meta["vol_mm3"][n],
                                                  meta["heat_W"][n] * a.hs)])
json.dump(summary, open(tag + "_summary.json", "w"), indent=1)
log("SUMMARY", json.dumps({k: v for k, v in summary.items() if k != "flows_raw"}))
# Fluent's TUI write does not overwrite an existing file in batch mode (it silently kept stale files)
for ext in (".cas.h5", ".dat.h5"):
    if os.path.exists(tag + ext):
        os.replace(tag + ext, tag + "_old" + ext)
s.tui.file.write_case_data('"%s.cas.h5"' % tag)
log("saved", tag + ".cas.h5")

# process cleanup (same as run_variant.py: kill the whole Fluent tree by PID, else the batch hangs)
import psutil
cp_ = s._fluent_connection.connection_properties
pids = [p for p in (cp_.cortex_pid, cp_.fluent_host_pid) if p]
try:
    pids.append(psutil.Process(cp_.cortex_pid).ppid())
except Exception:
    pass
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
