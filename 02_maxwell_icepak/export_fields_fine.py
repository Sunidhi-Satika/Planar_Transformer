# Headless: export B and J on the y=0 (XZ) plane of the SOLVED v2 model to text files (no re-solve).
import ScriptEnv, os, time
ScriptEnv.Initialize("Ansoft.ElectronicsDesktop")
P = PARAMS
log = open(P["out"] + "/export.log", "w")
def LOG(m):
    log.write(str(m) + "\n"); log.flush()
oProject = oDesktop.OpenProject(P["project"])
d = oProject.SetActiveDesign(P["design"])
fr = d.GetModule("FieldsReporter")
start = ["6mm", "0mm", "0mm"]; stop = ["26mm", "0mm", "5.1mm"]; step = ["0.1mm", "0.1mm", "0.02mm"]
for qty, fname in (("J", "J_xz_fine.fld"),):
    path = P["out"] + "/" + fname
    opt = ["NAME:ExportOption", "IncludePtInOutput:=", True, "RefCSName:=", "Global", "PtInSI:=", True, "FieldInRefCS:=", False]
    variants = [
        (path, start, stop, step, "Setup1 : LastAdaptive", ["Freq:=", "120kHz", "Phase:=", "0deg"], opt),
        (path, start, stop, step, "Setup1 : LastAdaptive", ["Freq:=", "120kHz", "Phase:=", "0deg"], opt, "Cartesian", ["0mm", "0mm", "0mm"], False),
        (path, start, stop, step, "Setup1 : LastAdaptive", ["Freq:=", "120kHz", "Phase:=", "0deg"], opt),
        (path, [-0.034, 0.0, -0.006], [0.034, 0.0, 0.011], [0.0004, 0.0004, 0.0002], "Setup1 : LastAdaptive", ["Freq:=", "120kHz", "Phase:=", "0deg"], opt),
    ]
    ok = False
    for i, v in enumerate(variants):
        try:
            fr.CalcStack("clear")
            fr.EnterQty(qty)
            fr.ExportOnGrid(*v)
            time.sleep(1)
            LOG("%s variant %d -> exists=%s size=%s" % (qty, i, os.path.exists(path), os.path.getsize(path) if os.path.exists(path) else 0))
            if os.path.exists(path):
                ok = True; break
        except Exception as e:
            LOG("%s variant %d FAIL %s" % (qty, i, str(e)[-260:]))
LOG("DONE")
