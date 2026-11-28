PARAMS = {'project': 'D:/project_files_all/padhihenu/02_maxwell_icepak/runs/free_d1_block_L12_4oz_120k_N12_nosh_fast/free_d1_block_L12_4oz_120k_N12_nosh.aedt', 'design': 'free_d1_block_L12_4oz_120k_N12_nosh', 'out': 'D:/project_files_all/padhihenu/02_maxwell_icepak/thermal_export'}
# Headless, on the SOLVED v2 project: (1) export the assembly as STEP, (2) per-object ohmic loss for every copper ring (fields calculator).
import ScriptEnv, os
ScriptEnv.Initialize("Ansoft.ElectronicsDesktop")
P = PARAMS
log = open(P["out"] + "/thermal_export.log", "w")
def LOG(m):
    log.write(str(m) + "\n"); log.flush()
oProject = oDesktop.OpenProject(P["project"])
d = oProject.SetActiveDesign(P["design"])
ed = d.SetActiveEditor("3D Modeler")
objs = [o for o in ed.GetObjectsInGroup("Solids")]
LOG("solids: %d  %s" % (len(objs), objs[:6]))
sel = [o for o in objs if o != "Region"]
# ---------------- STEP export
step = P["out"] + "/assembly.step"
for i, arg in enumerate((",".join(sel), sel)):
    try:
        ed.Export(["NAME:ExportParameters", "AllowRegionDependentPartSelectionForPMLCreation:=", True, "AllowRegionSelectionForPMLCreation:=", True,
                   "Selections:=", arg, "File Name:=", step, "Major Version:=", -1, "Minor Version:=", -1])
        LOG("STEP export variant %d exists=%s size=%s" % (i, os.path.exists(step), os.path.getsize(step) if os.path.exists(step) else 0))
        if os.path.exists(step):
            break
    except Exception as e:
        LOG("STEP export variant %d FAIL %s" % (i, str(e)[-200:]))
# ---------------- per-ring ohmic loss
fr = d.GetModule("FieldsReporter")
sol = "Setup1 : LastAdaptive"; var = ["Freq:=", "120kHz", "Phase:=", "0deg"]
res = {}
qnames = ["OhmicLoss", "Ohmic_Loss"]
qname = None
for q in qnames:
    try:
        fr.CalcStack("clear"); fr.EnterQty(q); fr.EnterVol("Core"); fr.CalcOp("Integrate"); fr.ClcEval(sol, var)
        v = fr.GetTopEntryValue(sol, var)
        LOG("quantity %s works: Core -> %s" % (q, v)); qname = q; break
    except Exception as e:
        LOG("quantity %s FAIL %s" % (q, str(e)[-160:]))
if qname:
    for o in sel:
        try:
            fr.CalcStack("clear"); fr.EnterQty(qname); fr.EnterVol(o); fr.CalcOp("Integrate"); fr.ClcEval(sol, var)
            res[o] = fr.GetTopEntryValue(sol, var)[0]
        except Exception as e:
            LOG("loss %s FAIL %s" % (o, str(e)[-120:]))
f = open(P["out"] + "/object_loss.csv", "w")
f.write("object,ohmic_loss_W\n")
for k in sel:
    f.write("%s,%s\n" % (k, res.get(k, "")))
f.close()
LOG("DONE n_loss=%d" % len(res))
