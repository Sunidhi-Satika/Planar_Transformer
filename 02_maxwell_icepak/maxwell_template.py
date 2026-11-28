# -*- coding: utf-8 -*-
# AEDT IronPython (2.7) script.  PARAMS is injected by build_maxwell.py from the optimizer's design table.
# Builds: E64/10/50 + plate (real centre-leg gap), P/S windings as separate rectangular ring conductors (series-connected by the
# Maxwell winding definition), eddy-current setup at f_sw, inductance matrix, loss report.  Results -> outdir\results.csv
import ScriptEnv
import math
import os
ScriptEnv.Initialize("Ansoft.ElectronicsDesktop")

P = PARAMS   # noqa: F821  (injected)
OUT = P["outdir"]
logf = open(os.path.join(OUT, "build.log"), "w")


def LOG(m):
    logf.write(str(m) + "\n")
    logf.flush()


oProject = oDesktop.NewProject()
oProject.InsertDesign("Maxwell 3D", P["name"], "EddyCurrent", "")
oDesign = oProject.SetActiveDesign(P["name"])
oEditor = oDesign.SetActiveEditor("3D Modeler")
oDef = oProject.GetDefinitionManager()
oEditor.SetModelUnits(["NAME:Units Parameter", "Units:=", "mm", "Rescale:=", False])

# ------------------------------------------------------------------ materials
if not oDef.DoesMaterialExist("Ferroxcube_3C97"):
    oDef.AddMaterial(["NAME:Ferroxcube_3C97", "CoordinateSystemType:=", "Cartesian", "BulkOrSurfaceType:=", 1,
                      ["NAME:PhysicsTypes", "set:=", ["Electromagnetic"]],
                      "permeability:=", "3000", "conductivity:=", "0.2"])
LOG("material ok")


def mm(v):
    return "%.5fmm" % v


def box(name, x, y, z, dx, dy, dz, mat, color="(143 175 143)", solve=True):
    oEditor.CreateBox(["NAME:BoxParameters", "XPosition:=", mm(x), "YPosition:=", mm(y), "ZPosition:=", mm(z),
                       "XSize:=", mm(dx), "YSize:=", mm(dy), "ZSize:=", mm(dz)],
                      ["NAME:Attributes", "Name:=", name, "MaterialValue:=", "\"%s\"" % mat, "Color:=", color, "SolveInside:=", solve])


# ------------------------------------------------------------------ E64/10/50 + plate (centre-leg gap towards the plate)
A_, F_, C_, WW, WH = 64.0, 50.8, 10.2, 21.8, 5.1          # length, depth, centre-leg width, window width/height  [datasheet]
LG = P["lg_mm"]
hx = A_ / 2.0
box("Cbase", -hx, -F_ / 2, -WH, A_, F_, WH, "Ferroxcube_3C97", "(60 60 60)")
box("Ccentre", -C_ / 2, -F_ / 2, 0.0, C_, F_, WH - LG, "Ferroxcube_3C97", "(60 60 60)")
box("Cleft", -hx, -F_ / 2, 0.0, hx - (C_ / 2 + WW), F_, WH, "Ferroxcube_3C97", "(60 60 60)")
box("Cright", C_ / 2 + WW, -F_ / 2, 0.0, hx - (C_ / 2 + WW), F_, WH, "Ferroxcube_3C97", "(60 60 60)")
box("Cplate", -hx, -F_ / 2, WH, A_, F_, WH, "Ferroxcube_3C97", "(60 60 60)")
oEditor.Unite(["NAME:Selections", "Selections:=", "Cbase,Ccentre,Cleft,Cright,Cplate"], ["NAME:UniteParameters", "KeepOriginals:=", False])
oEditor.ChangeProperty(["NAME:AllTabs", ["NAME:Geometry3DAttributeTab", ["NAME:PropServers", "Cbase"], ["NAME:ChangedProps", ["NAME:Name", "Value:=", "Core"]]]])
LOG("core ok, gap=%s mm" % LG)

# ------------------------------------------------------------------ windings: rings per layer
W = P["w_mm"]; G = P["g_mm"]; PITCH = W + G; PULL = P["pull_mm"]; ECL = P["end_clear_mm"]
H = P["h_mm"]; T = P["t"]; STAG = P["stag_mm"]; SLIT = 0.4
seq = P["seq"]; L = len(seq)
HL = P.get("h_layers_mm") or [H] * L          # per-layer copper thickness (mixed-copper stack-ups)
# vertical positions (top -> bottom): layer thickness H, gaps d_ps / d_pp
zs = []
zc = 0.0
for i in range(L):
    if i > 0:
        zc += P["d_ps_mm"] if seq[i] != seq[i - 1] else P["d_pp_mm"]
    zs.append(zc)
    zc += HL[i]
HS = zc
zb = (WH - HS) / 2.0 if P["bias"] == 0 else 0.2        # bottom of the stack
ztop = zb + HS
LOG("stack height %.3f mm, bottom z=%.3f" % (HS, zb))
ring_names = {1: [], -1: []}
term_names = {1: [], -1: []}
all_rings = []
k = 0
for i in range(L):
    pol = seq[i]
    z0 = ztop - zs[i] - HL[i]
    for r in range(T):
        sh = STAG if pol < 0 else 0.0
        X = C_ / 2 + PULL + W / 2 + r * PITCH + sh
        Y = F_ / 2 + ECL + W / 2 + r * PITCH + sh
        nm = "%s_L%d_R%d" % ("P" if pol > 0 else "S", i + 1, r)
        box(nm + "_o", -(X + W / 2), -(Y + W / 2), z0, 2 * (X + W / 2), 2 * (Y + W / 2), HL[i], "copper", "(230 110 30)")
        box(nm + "_i", -(X - W / 2), -(Y - W / 2), z0, 2 * (X - W / 2), 2 * (Y - W / 2), HL[i], "copper")
        oEditor.Subtract(["NAME:Selections", "Blank Parts:=", nm + "_o", "Tool Parts:=", nm + "_i"], ["NAME:SubtractParameters", "KeepOriginals:=", False])
        oEditor.ChangeProperty(["NAME:AllTabs", ["NAME:Geometry3DAttributeTab", ["NAME:PropServers", nm + "_o"], ["NAME:ChangedProps", ["NAME:Name", "Value:=", nm]]]])
        # one terminal sheet per ring: a cross-section that cuts the closed ring completely (YZ plane at x = 0, top end segment).
        # Width runs along Y, Height along Z (WhichAxis = X)
        tn = "T_%s" % nm
        oEditor.CreateRectangle(["NAME:RectangleParameters", "IsCovered:=", True, "XStart:=", mm(0.0), "YStart:=", mm(Y - W / 2), "ZStart:=", mm(z0),
                                 "Width:=", mm(W), "Height:=", mm(HL[i]), "WhichAxis:=", "X"],
                                ["NAME:Attributes", "Name:=", tn, "Color:=", "(0 0 255)", "Transparency:=", 0.5])
        term_names[pol].append((tn, "in"))
        ring_names[pol].append(nm)
        all_rings.append(nm)
        k += 1
LOG("rings created: %d" % k)

# ------------------------------------------------------------------ magnetic shunt sheet in the P-S gap (ferrite-polymer, mu_r from PARAMS)
if P.get("shunt", False):
    if not oDef.DoesMaterialExist("Shunt_mu"):
        oDef.AddMaterial(["NAME:Shunt_mu", "CoordinateSystemType:=", "Cartesian", "BulkOrSurfaceType:=", 1,
                          ["NAME:PhysicsTypes", "set:=", ["Electromagnetic"]],
                          "permeability:=", "%.3f" % P["mu_sh"], "conductivity:=", "0"])
    shunt_names = []
    for n_sh, ib in enumerate([i for i in range(1, L) if seq[i] != seq[i - 1]]):    # one sheet in EVERY primary-secondary gap
        z_gap_top = ztop - zs[ib - 1] - HL[ib - 1]
        z_gap_bot = ztop - zs[ib]
        zc_sh = 0.5 * (z_gap_top + z_gap_bot) - P["t_sh_mm"] / 2.0
        Xo = C_ / 2 + PULL + W / 2 + (T - 1) * PITCH + STAG + W / 2 + 0.3
        Yo = F_ / 2 + ECL + W / 2 + (T - 1) * PITCH + STAG + W / 2 + 0.3
        so = "Shunt%d_o" % n_sh; si = "Shunt%d_i" % n_sh; sn = "Shunt" if n_sh == 0 else "Shunt_%d" % n_sh
        box(so, -Xo, -Yo, zc_sh, 2 * Xo, 2 * Yo, P["t_sh_mm"], "Shunt_mu", "(120 120 200)")
        box(si, -(C_ / 2 + 0.5), -(F_ / 2 + 0.5), zc_sh - 0.05, C_ + 1.0, F_ + 1.0, P["t_sh_mm"] + 0.1, "air")
        oEditor.Subtract(["NAME:Selections", "Blank Parts:=", so, "Tool Parts:=", si], ["NAME:SubtractParameters", "KeepOriginals:=", False])
        oEditor.ChangeProperty(["NAME:AllTabs", ["NAME:Geometry3DAttributeTab", ["NAME:PropServers", so], ["NAME:ChangedProps", ["NAME:Name", "Value:=", sn]]]])
        shunt_names.append(sn)
        LOG("shunt %s ok: z=%.3f..%.3f mm, mu=%.1f" % (sn, zc_sh, zc_sh + P["t_sh_mm"], P["mu_sh"]))

# ------------------------------------------------------------------ visualisation cut plane (sheet at y=0 through the whole model; no material, no effect on the solution)
if P.get("cutplane", False):
    oEditor.CreateRectangle(["NAME:RectangleParameters", "IsCovered:=", True, "XStart:=", mm(-34.0), "YStart:=", mm(0.0), "ZStart:=", mm(-6.0),
                             "Width:=", mm(17.5), "Height:=", mm(68.0), "WhichAxis:=", "Y"],
                            ["NAME:Attributes", "Name:=", "CutXZ", "Color:=", "(255 255 255)", "Transparency:=", 0.9])
    LOG("cut plane CutXZ created")

# ------------------------------------------------------------------ FR-4 PCB (magnetically transparent; kept for visualisation, Q3D and Icepak)
if P.get("fr4", True):
    ylast = F_ / 2 + ECL + W / 2 + (T - 1) * PITCH + STAG
    BX = A_ / 2 + 6.0
    BY = ylast + W / 2 + 2.0
    box("PCB_FR4", -BX, -BY, zb, 2 * BX, 2 * BY, HS, "FR4_epoxy", "(30 140 60)")
    # clearance cut-outs: centre leg and the two outer-leg slots
    box("cut_centre", -(C_ / 2 + 0.4), -(F_ / 2 + 0.4), zb - 0.1, C_ + 0.8, F_ + 0.8, HS + 0.2, "air")
    box("cut_left", -(A_ / 2 + 0.4), -(F_ / 2 + 0.4), zb - 0.1, hx - (C_ / 2 + WW) + 0.4 + 0.0, F_ + 0.8, HS + 0.2, "air")
    box("cut_right", C_ / 2 + WW - 0.4, -(F_ / 2 + 0.4), zb - 0.1, hx - (C_ / 2 + WW) + 0.4 + 0.4, F_ + 0.8, HS + 0.2, "air")
    oEditor.Subtract(["NAME:Selections", "Blank Parts:=", "PCB_FR4", "Tool Parts:=", "cut_centre,cut_left,cut_right"], ["NAME:SubtractParameters", "KeepOriginals:=", False])
    oEditor.Subtract(["NAME:Selections", "Blank Parts:=", "PCB_FR4", "Tool Parts:=", ",".join(all_rings)], ["NAME:SubtractParameters", "KeepOriginals:=", True])
    if P.get("shunt", False):
        oEditor.Subtract(["NAME:Selections", "Blank Parts:=", "PCB_FR4", "Tool Parts:=", ",".join(shunt_names)], ["NAME:SubtractParameters", "KeepOriginals:=", True])
    LOG("FR4 board ok")

# ------------------------------------------------------------------ region
oEditor.CreateRegion(["NAME:RegionParameters", "+XPaddingType:=", "Percentage Offset", "+XPadding:=", "40", "-XPaddingType:=", "Percentage Offset", "-XPadding:=", "40",
                      "+YPaddingType:=", "Percentage Offset", "+YPadding:=", "40", "-YPaddingType:=", "Percentage Offset", "-YPadding:=", "40",
                      "+ZPaddingType:=", "Percentage Offset", "+ZPadding:=", "60", "-ZPaddingType:=", "Percentage Offset", "-ZPadding:=", "60"],
                     ["NAME:Attributes", "Name:=", "Region", "Color:=", "(143 175 143)", "Transparency:=", 0.9, "PartName:=", "", "MaterialValue:=", "\"vacuum\"", "SolveInside:=", True])
LOG("region ok")

# ------------------------------------------------------------------ excitations
oB = oDesign.GetModule("BoundarySetup")
tnames = {1: [], -1: []}
n = 0
for pol in (1, -1):
    for (tn, tag) in term_names[pol]:
        cn = "CT_" + tn
        # current ENTERS through the right slit face (tag 'in') and leaves through the left one -> clockwise ring seen from +z
        try:
            oB.AssignCoilTerminal(["NAME:" + cn, "Objects:=", [tn], "Conductor number:=", "1", "PolarityType:=", "Positive" if tag == "in" else "Negative"])
        except Exception as e:
            LOG("PolarityType form failed: %s -> trying 'Point out of terminal'" % e)
            oB.AssignCoilTerminal(["NAME:" + cn, "Objects:=", [tn], "Conductor number:=", "1", "Point out of terminal:=", (tag != "in")])
        tnames[pol].append(cn)
        n += 1
LOG("terminals %d ok" % n)
Ilp = P["I_load_pk"]; Im = P["I_mag_pk"]
I1 = math.sqrt(Ilp ** 2 + Im ** 2); ph1 = -math.degrees(math.atan2(Im, Ilp))
oB.AssignWindingGroup(["NAME:Winding1", "Type:=", "Current", "IsSolid:=", True, "Current:=", "%.4fA" % I1, "Resistance:=", "0ohm", "Inductance:=", "0nH",
                       "Voltage:=", "0mV", "ParallelBranchesNum:=", "1", "Phase:=", "%.3fdeg" % ph1])
oB.AssignWindingGroup(["NAME:Winding2", "Type:=", "Current", "IsSolid:=", True, "Current:=", "%.4fA" % Ilp, "Resistance:=", "0ohm", "Inductance:=", "0nH",
                       "Voltage:=", "0mV", "ParallelBranchesNum:=", "1", "Phase:=", "180deg"])
oB.AddWindingTerminals("Winding1", tnames[1])
oB.AddWindingTerminals("Winding2", tnames[-1])
LOG("windings ok  I1=%.3f A@%.1fdeg  I2=%.3f A@180" % (I1, ph1, Ilp))

oPS = oDesign.GetModule("MaxwellParameterSetup")
_variants = [
    ["NAME:Matrix1", ["NAME:MatrixEntry", ["NAME:MatrixEntry", "Source:=", "Winding1", "NumberOfTurns:=", "1"],
                      ["NAME:MatrixEntry", "Source:=", "Winding2", "NumberOfTurns:=", "1"]], ["NAME:MatrixGroup"]],
    ["NAME:Matrix1", "MatrixEntry:=", ["NAME:MatrixEntry", "Source:=", "Winding1", "NumberOfTurns:=", "1"],
     "MatrixEntry:=", ["NAME:MatrixEntry", "Source:=", "Winding2", "NumberOfTurns:=", "1"], "MatrixGroup:=", []],
    ["NAME:Matrix1", ["NAME:MatrixEntry", ["NAME:MatrixEntry", "Source:=", "Winding1", "NumberOfTurns:=", "1"],
                      ["NAME:MatrixEntry", "Source:=", "Winding2", "NumberOfTurns:=", "1"]]],
]
_ok = False
for _v in _variants:
    try:
        oPS.AssignMatrix(_v)
        _ok = True
        break
    except Exception as e:
        LOG("AssignMatrix variant failed: %s" % e)
LOG("matrix ok=%s" % _ok)

# ------------------------------------------------------------------ mesh
oM = oDesign.GetModule("MeshSetup")
delta_mm = P["delta_mm"]
oM.AssignSkinDepthOp(["NAME:SkinDepth1", "RefineInside:=", False, "Enabled:=", True, "Objects:=", all_rings, "RestrictElem:=", False,
                      "NumMaxElem:=", "1000", "SkinDepth:=", "%.4fmm" % delta_mm, "SurfTriMaxLength:=", "%.2fmm" % P["mesh_len_mm"], "NumLayers:=", "2"])
oM.AssignLengthOp(["NAME:CoreLen", "RefineInside:=", True, "Enabled:=", True, "Objects:=", ["Core"], "RestrictElem:=", False, "NumMaxElem:=", "1000",
                   "RestrictLength:=", True, "MaxLength:=", "%.2fmm" % P["core_len_mm"]])
if P.get("shunt", False):
    oM.AssignLengthOp(["NAME:ShuntLen", "RefineInside:=", True, "Enabled:=", True, "Objects:=", shunt_names, "RestrictElem:=", False, "NumMaxElem:=", "1000",
                       "RestrictLength:=", True, "MaxLength:=", "2.5mm"])
LOG("mesh ops ok")

# ------------------------------------------------------------------ setup
oA = oDesign.GetModule("AnalysisSetup")
oA.InsertSetup("EddyCurrent", ["NAME:Setup1", "Enabled:=", True, "MaximumPasses:=", P["max_passes"], "MinimumPasses:=", 2, "MinimumConvergedPasses:=", 1,
                               "PercentRefinement:=", 30, "SolveFieldOnly:=", False, "PercentError:=", P["percent_error"], "SolveMatrixAtLast:=", True,
                               "UseIterativeSolver:=", False, "RelativeResidual:=", 1e-05, "NonLinearResidual:=", 0.0001, "Frequency:=", "%.1fkHz" % P["f_kHz"],
                               "HasSweepSetup:=", False])
LOG("setup ok")
oProject.SaveAs(os.path.join(OUT, P["name"] + ".aedt"), True)
if not P.get("solve", True):
    oProject.Save()
    LOG("GEOMETRY ONLY - saved")
else:
    oDesign.ValidateDesign if False else None
    LOG("saved; analysing ...")
    oDesign.Analyze("Setup1")
    LOG("analysis done")

    # ------------------------------------------------------------------ results
    oR = oDesign.GetModule("ReportSetup")
    exprs = ["Matrix1.L(Winding1,Winding1)", "Matrix1.L(Winding2,Winding2)", "Matrix1.L(Winding1,Winding2)",
             "Matrix1.R(Winding1,Winding1)", "Matrix1.R(Winding2,Winding2)", "Matrix1.R(Winding1,Winding2)"]
    try:
        oR.CreateReport("Mat", "EddyCurrent", "Data Table", "Setup1 : LastAdaptive", [], ["Freq:=", ["All"]],
                        ["X Component:=", "Freq", "Y Component:=", exprs])
        oR.ExportToFile("Mat", os.path.join(OUT, "matrix.csv"))
        LOG("matrix report exported")
    except Exception as e:
        LOG("matrix report failed: %s" % e)
    for q in ("SolidLoss", "Ohmic_Loss", "CoreLoss"):
        try:
            oR.CreateReport("R_" + q, "EddyCurrent", "Data Table", "Setup1 : LastAdaptive", [], ["Freq:=", ["All"]], ["X Component:=", "Freq", "Y Component:=", [q]])
            oR.ExportToFile("R_" + q, os.path.join(OUT, q + ".csv"))
            LOG("exported " + q)
        except Exception as e:
            LOG("report %s failed: %s" % (q, e))
    oProject.Save()
    LOG("DONE")
    logf.close()
