"""Generate and run the Twin Builder LLC model of design v2 (headless).  Usage: python build_llc_tb.py [Vbat Io]"""
import sys, os, math, json, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__))
ANSYS = r"C:\Program Files\AnsysEM\v241\Win64\ansysedt.exe"
Vbat = float(sys.argv[1]) if len(sys.argv) > 1 else 360.0
Vbus = float(sys.argv[2]) if len(sys.argv) > 2 else 356.4
L11, L22, M = 193.94e-6, 195.95e-6, 192.67e-6
f = 120e3; Lr = (L11 - M) + (L22 - M); Cr = 1 / ((2 * math.pi * f) ** 2 * Lr)
P = dict(outdir=os.path.join(HERE, ("tbt_v2_%dV" if "--tidy" in sys.argv else "tb_v2_%dV") % int(Vbat)).replace("\\", "/"), f=f, Vbus=Vbus, Vbat=Vbat, Cr=Cr, R1=0.1088, R2=0.1173, Lm=M, Lk1=L11 - M, Lk2=L22 - M, Rfe=20e3,
         Rbat=0.005, Vf=0.001, Rdiode=0.001, tedge=20e-9, tend=300e-6, hmin=1e-9, hmax=10e-9)
os.makedirs(P["outdir"], exist_ok=True)
script = os.path.join(P["outdir"], "run.py")
open(script, "w").write("PARAMS = " + repr(P) + "\n" + open(os.path.join(HERE, "llc_tb_template_tidy.py" if "--tidy" in sys.argv else "llc_tb_template.py")).read())
t0 = time.time()
cmd = f'start "" /WAIT /BELOWNORMAL /AFFINITY FF00 "{ANSYS}" -ng -batchoptions "" -RunScriptAndExit "{script.replace("/", chr(92))}"'
subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=7200)
print("done in %.0fs" % (time.time() - t0)); print(open(os.path.join(P["outdir"], "tb_build.log")).read()[-1200:])
