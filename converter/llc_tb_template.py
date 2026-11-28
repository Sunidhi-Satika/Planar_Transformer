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


def mk(n, x, y, full=True):
    return ed.CreateComponent(["NAME:ComponentProperties", "Name:=", (base + n) if full else n, "Id:=", "1"],
                              ["NAME:Attributes", "Page:=", 1, "X:=", x, "Y:=", y, "Angle:=", 0, "Flip:=", False])


def loc(c, p):
    return (ed.GetComponentPinLocation(c, p, 1), ed.GetComponentPinLocation(c, p, 0))


nw = [0]


def wire(a, b):
    nw[0] += 1
    return ed.CreateWire(["NAME:WireData", "Name:=", "w%d" % nw[0], "Points:=", ["(%f, %f)" % a, "(%f, %f)" % b]], ["NAME:Attributes", "Page:=", 1])


def setq(c, prop, val):
    ed.SetPropertyValue("Quantities", c, prop, val)


T = 1.0 / P["f"]
G = 0.06
# ---------------------------------------------------------------- primary side
vsq = mk("Sources:E", 0.0, 0.0)
ed.SetPropertyValue("PassedParameterTab", vsq, "Type", "ETRAPEZ")
tr = P["tedge"]
for p, v in (("AMPL", "%.6gV" % (2 * P["Vbus"])), ("OFF", "%.6gV" % (-P["Vbus"])), ("TDELAY", "0s"), ("TRISE", "%.6gs" % tr), ("TFALL", "%.6gs" % tr),
             ("PWIDTH", "%.9gs" % (T / 2 - tr)), ("TPERIO", "%.9gs" % T), ("PERIO", "1")):
    setq(vsq, p, v)
cr = mk("Passive Elements:C", 1 * G, 0.0); setq(cr, "C", "%.9guF" % (P["Cr"] * 1e6))
tp = mk("Transformers\\Single-Phase Systems:TFR1P1", 2 * G, 0.0)
ts = mk("Transformers\\Single-Phase Systems:TFR1P2", 2 * G + 0.025, 0.0)
setq(tp, "LM", "%.9guH" % (P["Lm"] * 1e6)); setq(tp, "LS1", "%.9guH" % (P["Lk1"] * 1e6)); setq(tp, "RCU1", "%.6gohm" % P["R1"]); setq(tp, "RFE", "%.6gohm" % P["Rfe"])
setq(ts, "LS2", "%.9guH" % (P["Lk2"] * 1e6)); setq(ts, "RCU2", "%.6gohm" % P["R2"]); setq(ts, "KTR", "1")
# ---------------------------------------------------------------- rectifier + battery (columns: S1 = D1/D3, S2 = D2/D4; C above A)
d1 = mk("Semiconductors System Level:D", 4 * G, 0.06)
d3 = mk("Semiconductors System Level:D", 4 * G, -0.06)
d2 = mk("Semiconductors System Level:D", 5 * G, 0.06)
d4 = mk("Semiconductors System Level:D", 5 * G, -0.06)
for dd in (d1, d2, d3, d4):
    setq(dd, "VF", "%.4gV" % P["Vf"]); setq(dd, "RB", "%.4gohm" % P["Rdiode"])
rb = mk("Passive Elements:R", 6 * G, 0.06); setq(rb, "R", "%.6gohm" % P["Rbat"])
eb = mk("Sources:E", 7 * G, 0.0); setq(eb, "EMF", "%.6gV" % P["Vbat"])
g1 = mk("GND", 0.0, -0.06, False)
g2 = mk("GND", 6 * G, -0.12, False)
# ---------------------------------------------------------------- wiring
wire(loc(vsq, "N2"), loc(cr, "N1"))
wire(loc(cr, "N2"), loc(tp, "N1_A"))
wire(loc(tp, "N1_B"), loc(g1, "gnd_term")); wire(loc(vsq, "N1"), loc(g1, "gnd_term"))
wire(loc(tp, "NX_A"), loc(ts, "NX_A")); wire(loc(tp, "NX_B"), loc(ts, "NX_B"))
wire(loc(ts, "N2_A"), loc(d1, "A")); wire(loc(d1, "A"), loc(d3, "C"))          # S1
wire(loc(ts, "N2_B"), loc(d2, "A")); wire(loc(d2, "A"), loc(d4, "C"))          # S2
wire(loc(d1, "C"), loc(d2, "C")); wire(loc(d2, "C"), loc(rb, "N1"))            # OUT+
wire(loc(d3, "A"), loc(d4, "A")); wire(loc(d4, "A"), loc(g2, "gnd_term"))      # OUT- (secondary ground)
wire(loc(eb, "N1"), loc(g2, "gnd_term"))
wire(loc(rb, "N2"), loc(eb, "N2"))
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
