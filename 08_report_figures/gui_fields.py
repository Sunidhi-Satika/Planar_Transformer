# Runs INSIDE the ANSYS GUI: opens the solved project, creates a field plot on the cut plane CutXZ, makes the solids see-through, fits the view.
import ScriptEnv, os
ScriptEnv.Initialize("Ansoft.ElectronicsDesktop")
P = PARAMS
log = open(P["log"], "w")
def LOG(m):
    log.write(str(m) + "\n"); log.flush()
oDesktop.RestoreWindow()
oProject = oDesktop.OpenProject(P["project"])
d = oProject.SetActiveDesign(P["design"])
ed = d.SetActiveEditor("3D Modeler")
fr = d.GetModule("FieldsReporter")
for obj in ("Core", "PCB_FR4", "Region"):
    for key, val in (("Display Wireframe", True),):
        try:
            ed.ChangeProperty(["NAME:AllTabs", ["NAME:Geometry3DAttributeTab", ["NAME:PropServers", obj], ["NAME:ChangedProps", ["NAME:" + key, "Value:=", val]]]])
            LOG("%s %s ok" % (obj, key))
        except Exception as e:
            LOG("%s %s fail %s" % (obj, key, str(e)[:60]))
qty = {"B": ("Mag_B", "B"), "J": ("Mag_J", "J")}[P["plot"]]
settings_variants = [
    ["NAME:PlotOnSurfaceSettings", "Filled:=", False, "IsoValType:=", "Fringe", "AddGrid:=", False, "MapTransparency:=", True, "Refine:=", 0, "Transparency:=", 0, "SmoothShade:=", True],
    ["NAME:PlotOnSurfaceSettings", "Filled:=", False, "IsoValType:=", "Fringe", "SmoothShade:=", True],
]
done = False
geoms = [[1, "Surface", "CutPlane", 1, "Global:XZ"], [1, "CutPlane", "Global:XZ"], [1, "Plane", "Global:XZ"]]
for i, (geom, sv) in enumerate([(g, v) for g in geoms for v in settings_variants]):
    try:
        fr.CreateFieldPlot(["NAME:" + qty[0] + "_cut", "SolutionName:=", "Setup1 : LastAdaptive", "UserSpecifyName:=", 0, "UserSpecifyFolder:=", 0, "QuantityName:=", qty[0], "PlotFolder:=", qty[1],
                            "StreamlinePlot:=", False, "AdaptationStep:=", -1, "IntrinsicVar:=", "Phase='0deg'", "PlotGeomInfo:=", geom,
                            "FilterBoxes:=", [0], sv], "Field")
        LOG("CreateFieldPlot variant %d OK geom=%s" % (i, geom)); done = True; break
    except Exception as e:
        LOG("CreateFieldPlot variant %d FAIL %s" % (i, str(e)[:200]))
try:
    LOG("plots: %s" % list(fr.GetFieldPlotNames()))
except Exception as e:
    LOG("GetFieldPlotNames fail")
try:
    ed.FitAll()
except Exception as e:
    pass
import time
time.sleep(8)
if done and P.get("export"):
    path = P["export"]
    fold = qty[1]; item = qty[0] + "_cut"
    for args in ((path, fold, item), (path, fold, item, "")):
        try:
            fr.ExportPlotImageToFile(*args); time.sleep(3)
            LOG("export %d args -> exists=%s" % (len(args), os.path.exists(path)))
            if os.path.exists(path):
                break
        except Exception as e:
            LOG("export fail: %s" % str(e)[:160])
    for args in ((path.replace(".png", "_view.png"), fold, item, 1600, 900), (path.replace(".png", "_view.png"), fold, item, 1600, 900, 1.0), (path.replace(".png", "_view.png"), fold, item, 1600, 900, "", "")):
        try:
            fr.ExportPlotImageWithViewToFile(*args); time.sleep(3)
            LOG("view export %d args exists=%s" % (len(args), os.path.exists(args[0])))
            if os.path.exists(args[0]):
                break
        except Exception as e:
            LOG("view export fail %d args: %s" % (len(args), str(e)[:200]))
