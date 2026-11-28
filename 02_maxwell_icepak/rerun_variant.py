"""Re-run an EXISTING Maxwell run's parameters with a different shunt (same geometry, gap, currents -> like-for-like).
Usage: python rerun_variant.py <base_run_dir> --tsh=1.4 --mu=30 [--fast] [--geom]"""
import sys, os, json, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__))
ANSYS = r"C:\Program Files\AnsysEM\v241\Win64\ansysedt.exe"
base = sys.argv[1]
P = json.load(open(os.path.join(base, "params.json")))
tsh = next((float(a.split("=")[1]) for a in sys.argv if a.startswith("--tsh=")), P.get("t_sh_mm", 0.3))
mu = next((float(a.split("=")[1]) for a in sys.argv if a.startswith("--mu=")), P.get("mu_sh", 8.0))
geom = "--geom" in sys.argv
root = P["name"].split("_shunt")[0].split("_nosh")[0]
P["name"] = f"{root}_shunt_t{tsh:g}_mu{mu:g}"
P["outdir"] = os.path.join(HERE, "runs", P["name"] + ("_geom" if geom else "_fast"))
os.makedirs(P["outdir"], exist_ok=True)
P.update(shunt=True, t_sh_mm=tsh, mu_sh=mu, solve=not geom)
script = os.path.join(P["outdir"], "run.py")
open(script, "w").write("PARAMS = " + repr(P) + "\n" + open(os.path.join(HERE, "maxwell_template.py")).read())
json.dump(P, open(os.path.join(P["outdir"], "params.json"), "w"), indent=1)
t0 = time.time()
cmd = f'start "" /WAIT /BELOWNORMAL /AFFINITY FF00 "{ANSYS}" -ng -batchoptions "" -RunScriptAndExit "{script}"'
r = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=6 * 3600)
print(P["name"], "exit", r.returncode, "%.0fs" % (time.time() - t0))
