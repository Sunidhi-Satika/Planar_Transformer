"""Set up and solve the steady conduction baseline in Fluent 24.1 (pyfluent 0.27 venv).

usage: python run_case.py <mesh.msh> <tag> [t_cool_C=65] [heat_scale=1.0] [pad_mm=0.75] [pad_k=3.0] [potting=potting|air]
Outputs: <tag>.cas.h5/.dat.h5, <tag>_zones.csv (T_max/T_mean/T_min per zone), <tag>_summary.json
"""
import sys, os, json, time, csv, threading
import ansys.fluent.core as pyfluent

mesh = sys.argv[1]; tag = sys.argv[2]
T_COOL = float(sys.argv[3]) if len(sys.argv) > 3 else 65.0
HS = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
PAD_MM = float(sys.argv[5]) if len(sys.argv) > 5 else 0.75
PAD_K = float(sys.argv[6]) if len(sys.argv) > 6 else 3.0
POT = sys.argv[7] if len(sys.argv) > 7 else "potting"
meta = json.load(open(os.path.splitext(mesh)[0] + "_meta.json"))
K0 = 273.15


def log(*a):
    print(*a, flush=True)


s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4,
                           ui_mode="no_gui", product_version="24.1.0", start_timeout=240,
                           cleanup_on_exit=True)
s.transcript.start(tag + ".trn", write_to_stdout=False)
st = s.settings
log("read mesh", mesh)
s.tui.file.read_case('"%s"' % mesh.replace("\\", "/"))
s.tui.define.models.energy("yes", "no", "no", "no", "no")

# ---------------- materials
MAT = {  # name: (k, rho, cp)
    "copper": (390.0, 8960.0, 385.0),
    "ferrite_3c97": (4.0, 4800.0, 750.0),
    "fr4": (0.3, 1850.0, 1100.0),
    "potting": (1.5, 1800.0, 1000.0),
    "air": (0.026, 1.1, 1005.0),
    "gap_pad": (PAD_K, 2500.0, 1000.0),
}
for n, (k, rho, cp) in MAT.items():
    m = st.setup.materials.solid.create(n)
    m.thermal_conductivity = {"option": "constant", "value": k}
    m.density = {"option": "constant", "value": rho}
    m.specific_heat = {"option": "constant", "value": cp}

zones = meta["names"]
zmat = {}
for n in zones:
    if n == "core": zmat[n] = "ferrite_3c97"
    elif n == "pcb_fr4": zmat[n] = "fr4"
    elif n == "potting": zmat[n] = POT
    elif n == "air_gap": zmat[n] = "air"
    else: zmat[n] = "copper"
qinfo = {}
for n in zones:
    z = st.setup.cell_zone_conditions.solid[n]
    z.material = zmat[n]
    vol_m3 = meta["vol_mm3"][n] * 1e-9
    q = HS * meta["heat_W"][n] / vol_m3 if vol_m3 > 0 and meta["heat_W"][n] > 0 else 0.0
    qinfo[n] = q
    if q > 0:
        z.source_terms.sources = True
        z.source_terms.source_terms["energy"] = [{"option": "constant", "constant": q}] \
            if False else [{"option": "value", "value": q}]
log("sources set; total W =", round(sum(qinfo[n] * meta["vol_mm3"][n] * 1e-9 for n in zones), 4))

# ---------------- boundary conditions
cw = st.setup.boundary_conditions.wall["coldplate"]
cw.thermal.thermal_bc = "Temperature"
cw.thermal.t = {"option": "value", "value": T_COOL + K0}
cw.thermal.material = "gap_pad"
cw.thermal.wall_thickness = {"option": "value", "value": PAD_MM * 1e-3}
for w in st.setup.boundary_conditions.wall.get_object_names():
    if w.startswith("adiabatic"):
        ww = st.setup.boundary_conditions.wall[w]
        ww.thermal.thermal_bc = "Heat Flux"
        ww.thermal.q = {"option": "value", "value": 0.0}
log("bc set")

# ---------------- residual criteria (never stop early)
try:
    st.solution.monitor.residual.equations["energy"].absolute_criteria = 1e-15
except Exception as e:
    log("residual criteria not set:", str(e)[:120])

# ---------------- report definitions
rd = st.solution.report_definitions
for nm, rt in (("t_max", "volume-max"), ("t_min", "volume-min"), ("t_avg", "volume-average")):
    d = rd.volume.create(nm)
    d.report_type = rt
    d.field = "temperature"
    d.cell_zones = zones
    d.per_zone = True
log("report defs created")
try:
    h = rd.flux.create("q_cold")
    log("flux types:", h.report_type.allowed_values())
except Exception as e:
    log("flux def failed", str(e)[:150])

s.tui.solve.initialize.initialize_flow()


def stats():
    out = {}
    for d in rd.compute(report_defs=["t_max", "t_min", "t_avg"]):
        out.update(d)
    return out


def gmax(r):
    return max(v[0] for k, v in r.items() if k.startswith("t_max("))


t0 = time.time()
prev = None
for chunk in range(1, 40):
    s.tui.solve.iterate(100)
    r = stats()
    cur = gmax(r)
    log("chunk", chunk, "Tmax_C", round(cur - K0, 4), "elapsed", round(time.time() - t0), "s")
    if prev is not None and abs(cur - prev) < 0.002 and chunk >= 3:
        break
    prev = cur
log("solve done")

# heat balance at the cold plate
hb = None
try:
    h = rd.flux["q_cold"]
    h.report_type = "flux-heattransfer"
    h.boundaries = ["coldplate"]
    hb = {}
    for d in rd.compute(report_defs=["q_cold"]):
        hb.update(d)
    log("heat balance raw:", hb)
except Exception as e:
    log("heat balance failed:", str(e)[:200])

r = stats()
rows = []
for n in zones:
    rows.append([n, r["t_max(%s)" % n][0] - K0, r["t_avg(%s)" % n][0] - K0, r["t_min(%s)" % n][0] - K0,
                 meta["vol_mm3"][n], meta["heat_W"][n] * HS])
with open(tag + "_zones.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["zone", "T_max_C", "T_mean_C", "T_min_C", "volume_mm3", "heat_W"])
    for row in rows:
        w.writerow([row[0]] + [round(x, 3) for x in row[1:]])
summary = dict(tag=tag, mesh=mesh, T_cool_C=T_COOL, heat_scale=HS, pad_mm=PAD_MM, pad_k=PAD_K, potting=POT,
               Tmax_C=gmax(r) - K0, heat_balance=str(hb), cells=sum(meta["cells"].values()))
json.dump(summary, open(tag + "_summary.json", "w"), indent=1)
log("SUMMARY", json.dumps(summary))
s.tui.file.write_case_data('"%s.cas.h5"' % tag)
log("saved", tag + ".cas.h5")
try:
    s.exit()
except Exception:
    pass
log("done")
os._exit(0)
