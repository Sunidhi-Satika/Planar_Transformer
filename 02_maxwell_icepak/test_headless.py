# Minimal AEDT IronPython smoke test: can we drive Maxwell 3D from the command line?
import ScriptEnv
ScriptEnv.Initialize("Ansoft.ElectronicsDesktop")
oDesktop.RestoreWindow()
oProject = oDesktop.NewProject()
oProject.InsertDesign("Maxwell 3D", "smoke", "EddyCurrent", "")
oDesign = oProject.SetActiveDesign("smoke")
oEditor = oDesign.SetActiveEditor("3D Modeler")
oEditor.SetModelUnits(["NAME:Units Parameter", "Units:=", "mm", "Rescale:=", False])
oEditor.CreateBox(["NAME:BoxParameters", "XPosition:=", "0mm", "YPosition:=", "0mm", "ZPosition:=", "0mm", "XSize:=", "10mm", "YSize:=", "10mm", "ZSize:=", "1mm"],
                  ["NAME:Attributes", "Name:=", "Box1", "MaterialValue:=", "\"copper\"", "SolveInside:=", True])
oProject.SaveAs("D:\\project_files_all\\padhihenu\\02_maxwell_icepak\\_smoke.aedt", True)
oDesktop.AddMessage("", "", 0, "SMOKE OK", "Info")
f = open("D:\\project_files_all\\padhihenu\\02_maxwell_icepak\\_smoke_ok.txt", "w")
f.write("ok")
f.close()
