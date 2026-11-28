"""Does the LLC work with the smaller leakage of the NO-SHUNT design (6.2 uH) at fixed frequency and a variable DC link?
Compares: v1 with shunt (Lr 9.6 uH) vs no-shunt (Lr 6.2 uH); then tolerance of Lr (+-10 %) and Cr (+-5 %) and a light-load point."""
import math, sys
sys.path.insert(0, "../05_optimizer")
import llc_sim as s
import physics as ph
from spec import MAT
from cores_ferroxcube import CORES
c = CORES["E64/10/50"]
CASES = {
    "v1 + shunt (Lr 9.6 uH)": dict(L11=95.04e-6, L22=98.22e-6, M=91.83e-6, R1=0.242, R2=0.285),
    "no shunt   (Lr 6.2 uH)": dict(L11=93.93e-6, L22=95.49e-6, M=91.59e-6, R1=0.210, R2=0.247),
}
def solve_point(cs, Vo, Itar, Cr_scale=1.0, Lscale=1.0, f=s.F0, Cr_nom=None):
    s.R1, s.R2, s.Lm = cs["R1"], cs["R2"], cs["M"]
    Lk1, Lk2 = (cs["L11"] - cs["M"]) * Lscale, (cs["L22"] - cs["M"]) * Lscale
    Cr = Cr_nom * Cr_scale
    lo, hi = Vo * 0.85, Vo * 1.35
    for _ in range(14):
        Vb = 0.5 * (lo + hi); o, dt = s.sim(Vb, Vo, Lk1, Lk2, Cr, f=f, n_per=50); m = s.metrics(o, dt, Vo, f=f)
        if m["Io"] < Itar: lo = Vb
        else: hi = Vb
    # secondary current at the bridge switching instants (0 => ZCS rectifier turn-off, >0 => hard commutation)
    vb, i_s = o["vb"], o["is_"]
    ed = [abs(i_s[k]) for k in range(1, len(vb)) if vb[k] != vb[k - 1]]
    m["Is_edge"] = sum(ed) / len(ed) if ed else float("nan")
    m["Vbus"] = Vb
    m["Pcu"] = cs["R1"] * m["Ip_rms"] ** 2 + cs["R2"] * m["Is_rms"] ** 2
    m["Pcore"] = float(ph.core_loss_density(f, m["Bpk"], c["Pv100_200"] / c["Ve"], MAT)) * c["Ve"]
    m["eff"] = 100 * m["P_out"] / (m["P_out"] + m["Pcu"] + m["Pcore"])
    return m
if __name__ == "__main__":
    hdr = f"{'Vbat':>5} {'Iout':>5} {'Vbus':>6} {'Ip_rms':>7} {'Ip_pk':>6} {'Is_rms':>7} {'I_zvs':>6} {'Is@edge':>8} {'Vcr_pk':>7} {'Pcu':>6} {'Pcore':>6} {'eff%':>6}"
    for name, cs in CASES.items():
        Lr = (cs["L11"] - cs["M"]) + (cs["L22"] - cs["M"]); Cr = 1 / ((2 * math.pi * s.F0) ** 2 * Lr)
        print(f"\n== {name}: Lr={Lr*1e6:.2f} uH, Cr={Cr*1e9:.0f} nF, Zr={math.sqrt(Lr/Cr):.1f} ohm, fr={s.F0/1e3:.0f} kHz, Q(full load 360 V)={math.sqrt(Lr/Cr)/(8*360**2/(math.pi**2*3300)):.2f}")
        print(hdr)
        for Vo, I in ((250, 9.2), (360, 9.17), (450, 7.33), (360, 1.0)):
            m = solve_point(cs, Vo, I, Cr_nom=Cr)
            print(f"{Vo:5d} {m['Io']:5.2f} {m['Vbus']:6.1f} {m['Ip_rms']:7.2f} {m['Ip_pk']:6.1f} {m['Is_rms']:7.2f} {m['I_edge']:6.2f} {m['Is_edge']:8.2f} {m['Vc_pk']:7.0f} {m['Pcu']:6.1f} {m['Pcore']:6.1f} {m['eff']:6.2f}", flush=True)
    # tolerance study on the no-shunt design at 360 V / 3.3 kW
    cs = CASES["no shunt   (Lr 6.2 uH)"]; Lr = (cs["L11"] - cs["M"]) + (cs["L22"] - cs["M"]); Cr = 1 / ((2 * math.pi * s.F0) ** 2 * Lr)
    print("\n== tolerance, no shunt, 360 V / 9.17 A, open-loop fixed 160 kHz (fr shifts with Lr and Cr)")
    print(f"{'Lr':>6} {'Cr':>6} {'fr kHz':>7} {'Vbus':>6} {'Ip_rms':>7} {'I_zvs':>6} {'Is@edge':>8} {'eff%':>6}")
    for ls in (0.9, 1.0, 1.1):
        for cscale in (0.95, 1.0, 1.05):
            m = solve_point(cs, 360, 9.17, Cr_scale=cscale, Lscale=ls, Cr_nom=Cr)
            fr = 1 / (2 * math.pi * math.sqrt(Lr * ls * Cr * cscale))
            print(f"{ls:6.2f} {cscale:6.2f} {fr/1e3:7.1f} {m['Vbus']:6.1f} {m['Ip_rms']:7.2f} {m['I_edge']:6.2f} {m['Is_edge']:8.2f} {m['eff']:6.2f}", flush=True)
