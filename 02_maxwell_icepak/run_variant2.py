"""Generic Maxwell runner from a parameter dict built either from an optimizer CSV row or from design_v1 + overrides.
Usage: python run_variant2.py partial|thin [--fast] [--geom]"""
import sys, os, json, math, subprocess, time
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import build_maxwell as bm
from spec import SPEC
kind = sys.argv[1]; geom = "--geom" in sys.argv
if kind == "partial":
    f = pd.read_csv(os.path.join(HERE, "..", "05_optimizer", "out", "feasible.csv"))
    row = f[(f["topo"] == "pairs") & (f["stag_mm"] == 4.0) & (f["d_ps_mm"] == 0.8) & (f["bias"] == 0) & (f["sorder"] == "fwd")].iloc[0]; row.name = 0
    P = bm.params(row, True, geom, True); P["name"] = "partial_" + P["name"]
elif kind == "free":
    f = pd.read_csv(os.path.join(HERE, "..", "05_optimizer", "out", "noshunt_free_lr.csv"))
    row = f.iloc[0]; row.name = 0
    P = bm.params(row, True, geom, False); P["name"] = "free_" + P["name"]; P["shunt"] = False
else:
    P = json.load(open(os.path.join(HERE, "design_v1", "design_v1_params.json")))
    L = len(P["seq"]); h = [0.14] * L
    for i in (4, 5, 6, 7): h[i] = 0.07             # the four layers around the primary/secondary boundary: 2 oz instead of 4 oz
    P["h_layers_mm"] = h; P["name"] = "thin_cu_v1"; P["shunt"] = True; P["fr4"] = True; P["solve"] = not geom
P["outdir"] = os.path.join(HERE, "runs", P["name"] + ("_geom" if geom else "_fast")); os.makedirs(P["outdir"], exist_ok=True)
P.update(max_passes=3, percent_error=8.0, mesh_len_mm=6.0, core_len_mm=9.0)
script = os.path.join(P["outdir"], "run.py")
open(script, "w").write("PARAMS = " + repr(P) + "\n" + open(os.path.join(HERE, "maxwell_template.py")).read())
json.dump(P, open(os.path.join(P["outdir"], "params.json"), "w"), indent=1)
t0 = time.time()
cmd = f'start "" /WAIT /BELOWNORMAL /AFFINITY FF00 "{bm.ANSYS}" -ng -batchoptions "" -RunScriptAndExit "{script}"'
subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=6 * 3600)
print(P["name"], "done %.0fs" % (time.time() - t0))
print(open(os.path.join(P["outdir"], "build.log")).read()[-600:])
