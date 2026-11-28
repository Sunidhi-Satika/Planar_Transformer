# Runs INSIDE the ANSYS GUI (ansysedt.exe -RunScript): opens a project, activates a design, fits the view so a screenshot shows the model.
import ScriptEnv, time
ScriptEnv.Initialize("Ansoft.ElectronicsDesktop")
P = PARAMS
oDesktop.RestoreWindow()
oProject = oDesktop.OpenProject(P["project"])
d = oProject.SetActiveDesign(P["design"])
try:
    if P["kind"] == "tb":
        ed = d.SetActiveEditor("SchematicEditor")
        for m in ("ZoomToFit", "FitAll", "ZoomAll"):
            try:
                getattr(ed, m)(); break
            except Exception:
                pass
    else:
        ed = d.SetActiveEditor("3D Modeler")
        ed.FitAll()
        try:
            ed.ShowWindow()
        except Exception:
            pass
except Exception as e:
    pass
