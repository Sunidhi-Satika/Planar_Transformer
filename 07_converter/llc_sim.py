"""Independent time-domain model of the full-bridge LLC with design v1's transformer (Maxwell L matrix + AC resistance).
Ideal devices, diode-bridge rectifier, constant-voltage battery, fixed frequency = resonance (variable DC link => DCX-style operation).
T-model of the transformer (n=1): Lk1 = L11-M, Lk2 = L22-M, Lm = M ; ampere-turn balance i_p = i_m + i_s.
Usage: python llc_sim.py"""
import math, sys
sys.path.insert(0, "../05_optimizer")
import physics as ph
from spec import MAT
from cores_ferroxcube import CORES

# ---- transformer from Maxwell (coarse mesh) --------------------------------------------------
L11, L22, M = 95.04e-6, 98.22e-6, 91.83e-6
Lm = M
R1 = 0.242; R2 = 0.285            # ohm: Maxwell winding loss 47.8 W split equally at Ip=9.94 A, Is=9.16 A  [assumption: equal split]
F0 = 160e3
def sim(Vbus, Vo, Lk1, Lk2, Cr, f=F0, n_per=60, dt=5e-9, Rcore=None):
    T = 1.0 / f; steps = int(round(T / dt)); dt = T / steps
    ip = 0.0; im = 0.0; is_ = 0.0; vc = 0.0; st = 0
    cap = {}
    out = dict(ip=[], is_=[], im=[], vc=[], vm=[], vb=[])
    for per in range(n_per):
        rec = per >= n_per - 8
        for k in range(steps):
            vb = Vbus if k < steps // 2 else -Vbus
            def deriv(im, is_, vc, st):
                ipv = im + is_
                if st == 0:
                    vm = (vb - vc - R1 * im) / (1 + Lk1 / Lm)
                    dis = 0.0
                else:
                    vm = (vb - vc - R1 * ipv + Lk1 * (R2 * is_ + st * Vo) / Lk2) / (1 + Lk1 / Lm + Lk1 / Lk2)
                    dis = (vm - R2 * is_ - st * Vo) / Lk2
                dim = vm / Lm
                return dim, dis, ipv / Cr, vm
            # rectifier state transitions
            if st == 0:
                vm0 = (vb - vc - R1 * im) / (1 + Lk1 / Lm)
                if vm0 > Vo: st = 1
                elif vm0 < -Vo: st = -1
            elif st * is_ <= 0.0:
                st = 0; is_ = 0.0
            a = deriv(im, is_, vc, st)
            b = deriv(im + 0.5 * dt * a[0], is_ + 0.5 * dt * a[1], vc + 0.5 * dt * a[2], st)
            c = deriv(im + 0.5 * dt * b[0], is_ + 0.5 * dt * b[1], vc + 0.5 * dt * b[2], st)
            d = deriv(im + dt * c[0], is_ + dt * c[1], vc + dt * c[2], st)
            im += dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0])
            is_ += dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
            vc += dt / 6 * (a[2] + 2 * b[2] + 2 * c[2] + d[2])
            if st != 0 and st * is_ <= 0.0: is_ = 0.0; st = 0
            if rec:
                out["ip"].append(im + is_); out["is_"].append(is_); out["im"].append(im); out["vc"].append(vc); out["vm"].append(a[3]); out["vb"].append(vb)
    return out, dt

def metrics(o, dt, Vo, f=F0, tag=""):
    n = len(o["ip"]); ip = o["ip"]; is_ = o["is_"]; im = o["im"]; vm = o["vm"]; vb = o["vb"]
    rms = lambda x: math.sqrt(sum(v * v for v in x) / len(x))
    Io = sum(abs(v) for v in is_) / n
    # primary current at the falling/rising edge of the bridge voltage (ZVS needs inductive current)
    steps_per = int(round(1 / f / dt)); edge = []
    for k in range(1, n):
        if vb[k] != vb[k - 1]: edge.append((vb[k - 1], ip[k - 1]))
    zvs = [(math.copysign(1, a) * c) for a, c in edge]      # >0 => current continues in the old direction => ZVS
    # flux from v_m
    acc = 0.0; phi = []
    for v in vm:
        acc += v * dt; phi.append(acc)
    mean = sum(phi) / n; dphi = (max(phi) - min(phi))
    return dict(Io=Io, P_out=Vo * Io, Ip_rms=rms(ip), Ip_pk=max(abs(v) for v in ip), Is_rms=rms(is_), Is_pk=max(abs(v) for v in is_), Im_pk=max(abs(v) for v in im),
                Vc_pk=max(abs(v) for v in o["vc"]), I_edge=min(zvs) if zvs else float("nan"), Bpk=dphi / 2 / (12 * 519e-6), Pin=sum(v * c for v, c in zip(vb, ip)) / n)

if __name__ == "__main__":
    Lk1, Lk2 = L11 - M, L22 - M
    Lr = Lk1 + Lk2; Cr = 1 / ((2 * math.pi * F0) ** 2 * Lr)
    print(f"Lk1={Lk1*1e6:.2f} uH  Lk2={Lk2*1e6:.2f} uH  Lm={Lm*1e6:.1f} uH  Lr={Lr*1e6:.2f} uH  Cr={Cr*1e9:.1f} nF  fr={F0/1e3:.0f} kHz  Zr={math.sqrt(Lr/Cr):.1f} ohm")
    c = CORES["E64/10/50"]
    print(f"{'Vbat':>5} {'Iout':>6} {'Vbus':>7} {'Pout':>7} {'Ip_rms':>7} {'Ip_pk':>6} {'Is_rms':>7} {'Im_pk':>6} {'Vcr_pk':>7} {'I@edge':>7} {'B_pk':>6} {'Pcu':>6} {'Pcore':>6} {'eff_tx%':>8}")
    for Vo, Itar in ((250, 9.2), (360, 9.17), (450, 7.33)):
        lo, hi = Vo * 0.9, Vo * 1.3
        for _ in range(14):
            Vb = 0.5 * (lo + hi)
            o, dt = sim(Vb, Vo, Lk1, Lk2, Cr)
            m = metrics(o, dt, Vo)
            if m["Io"] < Itar: lo = Vb
            else: hi = Vb
        pcu = R1 * m["Ip_rms"] ** 2 + R2 * m["Is_rms"] ** 2
        pcore = float(ph.core_loss_density(F0, m["Bpk"], c["Pv100_200"] / c["Ve"], MAT)) * c["Ve"]
        eff = 100 * m["P_out"] / (m["P_out"] + pcu + pcore)
        print(f"{Vo:5d} {m['Io']:6.2f} {Vb:7.1f} {m['P_out']:7.0f} {m['Ip_rms']:7.2f} {m['Ip_pk']:6.1f} {m['Is_rms']:7.2f} {m['Im_pk']:6.2f} {m['Vc_pk']:7.0f} {m['I_edge']:7.2f} {m['Bpk']:6.3f} {pcu:6.1f} {pcore:6.1f} {eff:8.2f}", flush=True)
