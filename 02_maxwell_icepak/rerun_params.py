"""Re-run an existing Maxwell run's parameters (same geometry/currents) with extras, e.g. a visualisation cut plane.  Usage: python rerun_params.py <base_run_dir> <suffix>"""
import sys, os, json, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__))
ANSYS = r"C:\Program Files\AnsysEM\v241\Win64\ansysedt.exe"
base, suffix = sys.argv[1], sys.argv[2]
P = json.load(open(os.path.join(base, "params.json")))
P["name"] = P["name"].split("_fast")[0] + "_" + suffix
P["outdir"] = os.path.join(HERE, "runs", P["name"]); os.makedirs(P["outdir"], exist_ok=True)
P.update(cutplane=True, solve=True)
script = os.path.join(P["outdir"], "run.py")
open(script, "w").write("PARAMS = " + repr(P) + "\n" + open(os.path.join(HERE, "maxwell_template.py")).read())
json.dump(P, open(os.path.join(P["outdir"], "params.json"), "w"), indent=1)
t0 = time.time()
cmd = f'start "" /WAIT /BELOWNORMAL /AFFINITY FF00 "{ANSYS}" -ng -batchoptions "" -RunScriptAndExit "{script}"'
subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=6 * 3600)
print(P["name"], "done %.0fs" % (time.time() - t0))
