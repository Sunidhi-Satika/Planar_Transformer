import os, subprocess, time, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ANSYS = r"C:\Program Files\AnsysEM\v241\Win64\ansysedt.exe"
base = os.path.join(HERE, "runs", "free_d1_block_L12_4oz_120k_N12_nosh_fast")
P = dict(project=(base + "/free_d1_block_L12_4oz_120k_N12_nosh.aedt").replace("\\", "/"), design="free_d1_block_L12_4oz_120k_N12_nosh", out=(HERE + "/fields").replace("\\", "/"))
os.makedirs(HERE + "/fields", exist_ok=True)
script = os.path.join(HERE, "fields", "run_fine.py")
open(script, "w").write("PARAMS = " + repr(P) + "\n" + open(os.path.join(HERE, "export_fields_fine.py")).read())
cmd = f'start "" /WAIT /BELOWNORMAL /AFFINITY FF00 "{ANSYS}" -ng -batchoptions "" -RunScriptAndExit "{script}"'
t = time.time(); subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=1200)
print("done %.0fs" % (time.time() - t))
lg = os.path.join(HERE, "fields", "export.log")
print(open(lg).read() if os.path.exists(lg) else "no export.log")
print([(f, os.path.getsize(os.path.join(HERE, "fields", f))) for f in os.listdir(os.path.join(HERE, "fields")) if f.endswith("fine.fld")])
