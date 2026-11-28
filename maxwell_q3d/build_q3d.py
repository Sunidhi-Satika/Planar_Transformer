"""Q3D Extractor run of design v1: SAME geometry as the Maxwell model (generated from the same template), capacitance matrix between nets.
Nets: P (all primary rings), S (all secondary rings), Core (ferrite treated as a floating conductor - worst case for the HF coupling).
Usage: python build_q3d.py [--fast] [--eps_sh=10]
"""
import sys, os, json, subprocess, time

HERE = os.path.dirname(os.path.abspath(__file__))
ANSYS = r"C:\Program Files\AnsysEM\v241\Win64\ansysedt.exe"
fast = "--fast" in sys.argv
eps_sh = next((float(a.split("=")[1]) for a in sys.argv if a.startswith("--eps_sh=")), 10.0)

pp = next((a.split("=",1)[1] for a in sys.argv if a.startswith("--params=")), os.path.join(HERE, "design_v1", "design_v1_params.json"))
P = json.load(open(pp))
tag = next((a.split("=",1)[1] for a in sys.argv if a.startswith("--tag=")), "v1")
P["name"] = f"{tag}_q3d_eps{eps_sh:g}" + ("_fast" if fast else "")
P["outdir"] = os.path.join(HERE, "runs", P["name"])
os.makedirs(P["outdir"], exist_ok=True)
P.update(shunt=bool(P.get("shunt", True)), fr4=True, solve=True, eps_sh=eps_sh, max_passes=4 if fast else 8, percent_error=3.0 if fast else 1.0)

tpl = open(os.path.join(HERE, "maxwell_template.py")).read()
# 1) design type
tpl = tpl.replace('oProject.InsertDesign("Maxwell 3D", P["name"], "EddyCurrent", "")', 'oProject.InsertDesign("Q3D Extractor", P["name"], "", "")')
# 2) shunt = dielectric in Q3D
tpl = tpl.replace('"permeability:=", "%.3f" % P["mu_sh"], "conductivity:=", "0"])', '"permittivity:=", "%.3f" % P["eps_sh"]])')
# 3) keep only geometry (up to the Maxwell region block) and append the Q3D tail
cut = tpl.index("# ------------------------------------------------------------------ region")
geom = tpl[:cut]
tail = '''
# ------------------------------------------------------------------ Q3D: core as a conductor net, nets, setup
oEditor.ChangeProperty(["NAME:AllTabs", ["NAME:Geometry3DAttributeTab", ["NAME:PropServers", "Core"], ["NAME:ChangedProps", ["NAME:Material", "Value:=", "\\"copper\\""]]]])
# join the rings of each winding into ONE conductor (bridge bar per layer + a vertical post) - stands in for the PCB vias/jogs
Y0 = F_ / 2 + ECL + W / 2 + STAG * 0.0
for pol in (1, -1):
    lay = [i for i in range(L) if seq[i] == pol]
    shift = STAG if pol < 0 else 0.0
    ya = F_ / 2 + ECL + W / 2 + shift - W / 2
    yb = F_ / 2 + ECL + W / 2 + (T - 1) * PITCH + shift + W / 2
    parts = list(ring_names[pol])
    for i in lay:
        z0 = ztop - zs[i] - H
        bn = "bar_%s_%d" % ("P" if pol > 0 else "S", i + 1)
        box(bn, -W / 2, ya, z0, W, yb - ya, H, "copper", "(230 110 30)")
        parts.append(bn)
    zlo = min(ztop - zs[i] - H for i in lay)
    zhi = max(ztop - zs[i] for i in lay)
    pn = "post_%s" % ("P" if pol > 0 else "S")
    box(pn, -W / 2, yb - W, zlo, W, W, zhi - zlo, "copper", "(230 110 30)")
    parts.append(pn)
    oEditor.Unite(["NAME:Selections", "Selections:=", ",".join(parts)], ["NAME:UniteParameters", "KeepOriginals:=", False])
    ring_names[pol] = [parts[0]]
    LOG("winding %s united into %s" % ("P" if pol > 0 else "S", parts[0]))
oEditor.Subtract(["NAME:Selections", "Blank Parts:=", "PCB_FR4", "Tool Parts:=", ring_names[1][0] + "," + ring_names[-1][0]], ["NAME:SubtractParameters", "KeepOriginals:=", True])
oB = oDesign.GetModule("BoundarySetup")
oB.AssignSignalNet(["NAME:Net_P", "Objects:=", ring_names[1]])
oB.AssignSignalNet(["NAME:Net_S", "Objects:=", ring_names[-1]])
oB.AssignSignalNet(["NAME:Net_Core", "Objects:=", ["Core"]])
LOG("nets ok")
oA = oDesign.GetModule("AnalysisSetup")
oA.InsertSetup("Matrix", ["NAME:Setup1", "AdaptiveFreq:=", "200kHz", "SaveFields:=", False, "Enabled:=", True,
                          ["NAME:Cap", "MaxPass:=", P["max_passes"], "MinPass:=", 2, "MinConvPass:=", 1, "PerError:=", P["percent_error"], "PerRefine:=", 30,
                           "AutoIncreaseSolutionOrder:=", True, "SolutionOrder:=", "High"]])
LOG("setup ok")
oProject.SaveAs(os.path.join(OUT, P["name"] + ".aedt"), True)
oDesign.Analyze("Setup1")
LOG("analysis done")
done = False
for args in (
    [os.path.join(OUT, "cmatrix.txt"), "C", "", "Setup1:LastAdaptive", "Original", "ohm", "nH", "pF", "mSie", 200000.0, "Maxwell,Spice,Couple", 0, False, 15, 20, 1],
    [os.path.join(OUT, "cmatrix.txt"), "C", "", "Setup1:LastAdaptive", "Original", "ohm", "nH", "fF", "mSie", 200000.0, "Maxwell,Spice,Couple", 0, False, 15, 20, 1],
):
    try:
        oDesign.ExportMatrixData(*args)
        LOG("matrix exported: %s" % args[7])
        done = True
        break
    except Exception as e:
        LOG("ExportMatrixData failed: %s" % e)
if not done:
    try:
        oR = oDesign.GetModule("ReportSetup")
        oR.CreateReport("Cm", "Matrix", "Data Table", "Setup1 : LastAdaptive", [], ["Pass:=", ["All"]],
                        ["X Component:=", "Pass", "Y Component:=", ["C(Net_P,Net_P)", "C(Net_S,Net_S)", "C(Net_P,Net_S)", "C(Net_P,Net_Core)", "C(Net_S,Net_Core)", "C(Net_Core,Net_Core)"]])
        oR.ExportToFile("Cm", os.path.join(OUT, "cmatrix_report.csv"))
        LOG("report exported")
    except Exception as e:
        LOG("report failed: %s" % e)
oProject.Save()
LOG("DONE")
logf.close()
'''
script = os.path.join(P["outdir"], "run.py")
open(script, "w").write("PARAMS = " + repr(P) + "\n" + geom + tail)
json.dump(P, open(os.path.join(P["outdir"], "params.json"), "w"), indent=1)
t0 = time.time()
cmd = f'start "" /WAIT /BELOWNORMAL /AFFINITY FF00 "{ANSYS}" -ng -batchoptions "" -RunScriptAndExit "{script}"'
r = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=6 * 3600)
print(P["name"], "exit", r.returncode, "%.0fs" % (time.time() - t0))
print(open(os.path.join(P["outdir"], "build.log")).read() if os.path.exists(os.path.join(P["outdir"], "build.log")) else "no build.log")
