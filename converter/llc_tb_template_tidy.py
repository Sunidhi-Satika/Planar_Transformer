# AEDT IronPython: design-v2 LLC in Twin Builder.
# Full bridge (ideal) = +-Vbus trapezoid source, Cr, built-in single-phase transformer (TFR1P1 primary half + TFR1P2 secondary half = T-model with Lm, Lk1, Lk2, Rcu, Rfe),
# diode bridge, battery (EMF + ESR).  PARAMS is injected by build_llc_tb.py.
import ScriptEnv
import os
ScriptEnv.Initialize("Ansoft.ElectronicsDesktop")
P = PARAMS  # noqa: F821
OUT = P["outdir"]
logf = open(os.path.join(OUT, "tb_build.log"), "w")


def LOG(m):
    logf.write(str(m) + "\n")
    logf.flush()


oProject = oDesktop.NewProject()
oProject.InsertDesign("Twin Builder", "llc", "", "")
d = oProject.GetActiveDesign()
ed = d.SetActiveEditor("SchematicEditor")
base = "Simplorer Elements\\Basic Elements\\Circuit\\"


def mk(n, x, y, full=True, ang=0):
    return ed.CreateComponent(["NAME:ComponentProperties", "Name:=", (base + n) if full else n, "Id:=", "1"],
                              ["NAME:Attributes", "Page:=", 1, "X:=", x, "Y:=", y, "Angle:=", ang, "Flip:=", False])


def loc(c, p):
    return (ed.GetComponentPinLocation(c, p, 1), ed.GetComponentPinLocation(c, p, 0))


nw = [0]


def wire(a, b):
    nw[0] += 1
    return ed.CreateWire(["NAME:WireData", "Name:=", "w%d" % nw[0], "Points:=", ["(%f, %f)" % a, "(%f, %f)" % b]], ["NAME:Attributes", "Page:=", 1])


def setq(c, prop, val):
    ed.SetPropertyValue("Quantities", c, prop, val)


T = 1.0 / P["f"]
U = 0.00254   # schematic grid unit [m]


def mk2(n, gx, gy, ang=0, full=True):
    """place at grid coordinates (multiples of U)"""
    return mk(n, gx * U, gy * U, full, ang)


def owire(a, b, first="h"):
    """orthogonal (right-angle) wire from pin a to pin b; first='h' goes horizontal first, 'v' vertical first, None straight"""
    nw[0] += 1
    if first is None or abs(a[0] - b[0]) < 1e-9 or abs(a[1] - b[1]) < 1e-9:
        pts = ["(%f, %f)" % a, "(%f, %f)" % b]
    elif first == "h":
        pts = ["(%f, %f)" % a, "(%f, %f)" % (b[0], a[1]), "(%f, %f)" % b]
    else:
        pts = ["(%f, %f)" % a, "(%f, %f)" % (a[0], b[1]), "(%f, %f)" % b]
    return ed.CreateWire(["NAME:WireData", "Name:=", "w%d" % nw[0], "Points:=", pts], ["NAME:Attributes", "Page:=", 1])


# ---------------------------------------------------------------- primary side (left -> right: source, Cr, transformer)
vsq = mk2("Sources:E", 0, 0)
ed.SetPropertyValue("PassedParameterTab", vsq, "Type", "ETRAPEZ")
tr = P["tedge"]
for p, v in (("AMPL", "%.6gV" % (2 * P["Vbus"])), ("OFF", "%.6gV" % (-P["Vbus"])), ("TDELAY", "0s"), ("TRISE", "%.6gs" % tr), ("TFALL", "%.6gs" % tr),
             ("PWIDTH", "%.9gs" % (T / 2 - tr)), ("TPERIO", "%.9gs" % T), ("PERIO", "1")):
    setq(vsq, p, v)
cr = mk2("Passive Elements:C", 16, 1, 90); setq(cr, "C", "%.9guF" % (P["Cr"] * 1e6))
tp = mk2("Transformers\Single-Phase Systems:TFR1P1", 32, 0)
ts = mk2("Transformers\Single-Phase Systems:TFR1P2", 40, 0)
setq(tp, "LM", "%.9guH" % (P["Lm"] * 1e6)); setq(tp, "LS1", "%.9guH" % (P["Lk1"] * 1e6)); setq(tp, "RCU1", "%.6gohm" % P["R1"]); setq(tp, "RFE", "%.6gohm" % P["Rfe"])
setq(ts, "LS2", "%.9guH" % (P["Lk2"] * 1e6)); setq(ts, "RCU2", "%.6gohm" % P["R2"]); setq(ts, "KTR", "1")
# ---------------------------------------------------------------- rectifier + battery: columns S1 (D1 over D3) and S2 (D2 over D4); OUT+ rail on top, OUT- rail at the bottom
d1 = mk2("Semiconductors System Level:D", 52, 10)
d3 = mk2("Semiconductors System Level:D", 52, -10)
d2 = mk2("Semiconductors System Level:D", 66, 10)
d4 = mk2("Semiconductors System Level:D", 66, -10)
for dd in (d1, d2, d3, d4):
    setq(dd, "VF", "%.4gV" % P["Vf"]); setq(dd, "RB", "%.4gohm" % P["Rdiode"])
rb = mk2("Passive Elements:R", 80, 11, 90); setq(rb, "R", "%.6gohm" % P["Rbat"])
eb = mk2("Sources:E", 92, 0); setq(eb, "EMF", "%.6gV" % P["Vbat"])
g1 = mk2("GND", 0, -14, 0, False)
g2 = mk2("GND", 92, -22, 0, False)
# ---------------------------------------------------------------- wiring (all right angles)
owire(loc(vsq, "N2"), loc(cr, "N1"))                       # source top -> Cr
owire(loc(cr, "N2"), loc(tp, "N1_A"))                      # Cr -> transformer primary
owire(loc(vsq, "N1"), loc(tp, "N1_B"))                     # return rail
owire(loc(vsq, "N1"), loc(g1, "gnd_term"), "v")            # primary ground
owire(loc(tp, "NX_A"), loc(ts, "NX_A")); owire(loc(tp, "NX_B"), loc(ts, "NX_B"))
s1 = (loc(d1, "A")[0], loc(ts, "N2_A")[1])                 # node S1 on the left diode column, level with the transformer terminal
owire(loc(ts, "N2_A"), s1); owire(s1, loc(d1, "A"), "v"); owire(s1, loc(d3, "C"), "v")
s2 = (loc(d2, "A")[0], loc(ts, "N2_B")[1])
owire(loc(ts, "N2_B"), (s1[0] - 0.0, loc(ts, "N2_B")[1]), None) if False else None
# S2 runs under the S1 column: go down below the bridge-centre, then across, then up to the D2/D4 column
y_s2 = loc(ts, "N2_B")[1]
owire(loc(ts, "N2_B"), s2); owire(s2, loc(d2, "A"), "v"); owire(s2, loc(d4, "C"), "v")
owire(loc(d1, "C"), loc(d2, "C")); owire(loc(d2, "C"), loc(rb, "N1"))        # OUT+ rail
owire(loc(rb, "N2"), loc(eb, "N2"), "h")                                   # to battery +
owire(loc(d3, "A"), loc(d4, "A")); owire(loc(d4, "A"), loc(g2, "gnd_term"), "h")   # OUT- rail to secondary ground (via the corner under the battery)
owire(loc(eb, "N1"), loc(g2, "gnd_term"), "v")
LOG("schematic built: %d components, %d wires" % (len(ed.GetAllComponents()), nw[0]))
sim = d.GetModule("SimSetup")
sim.EditTransient("TR", ["NAME:TR", "Name:=", "TR", "TransientData:=", ["%.6gs" % P["tend"], "%.6gs" % P["hmin"], "%.6gs" % P["hmax"], False, "0"]])
oProject.SaveAs(os.path.join(OUT, "llc_v2.aedt"), True)
LOG("saved; analysing")
d.AnalyzeAll(True)
LOG("analysis done")
oProject.Save()
LOG("DONE")
logf.close()
