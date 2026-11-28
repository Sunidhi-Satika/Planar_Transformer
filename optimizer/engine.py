"""Vectorised design-space sweep engine for the planar LLC transformer.
Pipeline per topology group:  structural enumeration (core, f, N, copper, trace width, pullback)
 x  'extras' grid (d_ps, stagger, shunt, PCB bias, Ln)  ->  analytic physics  ->  hard-constraint masks  -> DataFrame.
"""
import json
import math
import os
import numpy as np
import pandas as pd
import physics as ph
from spec import SPEC, MAT, MU0, EPS0, COPPER, LAYERS, TOPOLOGIES, S_ORDER, D_PS, STAGGER, SHUNT, BIAS, PULLBACK, N_MAX
from cores_ferroxcube import CORES

CAL_FILE = os.path.join(os.path.dirname(__file__), "calibration.json")


def load_cal():
    """Calibration of the analytic leakage model against the 2D FEM (factors in calibration.json)."""
    if os.path.exists(CAL_FILE):
        return json.load(open(CAL_FILE))
    return dict(K_win=SPEC.K_win, tables={})


def core_table(spec=SPEC):
    """Only cores listed in spec.cores_allowed are ever considered (owner constraint: E64/10/50)."""
    out = {}
    for name, c in CORES.items():
        if name not in spec.cores_allowed:
            continue
        d = dict(c)
        d["D"] = ph.CORE_D[name]
        d["plate"] = d["D"] - d["win_h"]
        d["H_tot"] = d["D"] + d["plate"]                       # E + plate height
        d["vol_cm3"] = d["A"] * d["F"] * d["H_tot"] * 1e6      # physical volume of the assembled core
        d["Pv0"] = d["Pv100_200"] / d["Ve"]                    # W/m3 at 100 kHz / 200 mT / 100 C (datasheet max)
        out[name] = d
    return out


def lr_target(f, spec=SPEC):
    """LLC FHA design: Rac = 8 n^2 Vo^2/(pi^2 Po); Zr = Q*Rac; Lr = Zr/(2 pi f)."""
    Rac = 8 * spec.n_turns_ratio ** 2 * spec.Vo_nom ** 2 / (math.pi ** 2 * spec.P_out)
    return spec.Q_target * Rac / (2 * math.pi * f)


def stag_corr(topo, x, cal, which):
    """Empirical FEM-fitted multipliers for lateral stagger x = stagger / group breadth (1-D theory is invalid once groups are offset):
       which='L'  -> leakage multiplier,  which='FR' -> AC-resistance-factor multiplier.  exp(a1 x + a2 x^2) per stackup, from calibration.json."""
    tab = cal.get("tables", {})
    c = tab.get(topo) or tab.get("block") or {"L": [0.0, 0.0], "FR": [0.0, 0.0]}
    a1, a2 = c[which]
    return np.exp(a1 * x + a2 * x ** 2)


def enumerate_structure(topo, L, spec, cores, cal):
    """Yield structural rows (python loops only over cheap, discrete choices)."""
    seq = ph.topology_sequence(topo, L)
    if seq is None:
        return []
    Lw = L // 2
    Io = spec.P_out / spec.Vo_nom
    Is = math.pi / (2 * math.sqrt(2)) * Io                     # rms of half-sine rectifier current
    rows = []
    for cname, c in cores.items():
        for f in spec.f_list:
            Nmin = math.ceil(spec.V_flux / (4 * f * spec.B_hard * c["Ae"]))
            for N in range(Nmin, N_MAX + 1):
                if N % Lw:
                    continue
                t = N // Lw
                B = spec.V_flux / (4 * N * f * c["Ae"])
                Lr_t = lr_target(f, spec)
                Im_max = spec.V_op / (4 * (min(spec.Ln_list) * Lr_t) * f)
                Ip_max = math.sqrt(Is ** 2 + Im_max ** 2 / 3)
                for cuname, h in COPPER.items():
                    g = max(spec.min_turn_gap[h], 0.3e-3)
                    for pull in PULLBACK:
                        U = c["win_w"] - 1.0e-3 - pull          # copper span available (from setback to outer-leg clearance)
                        wmax = (U - (t - 1) * g) / t
                        wmin = max(Ip_max / (spec.J_max * h), 1.5e-3)
                        if wmax < wmin:
                            continue
                        ws = np.unique(np.round(np.geomspace(wmin, wmax, 4) * 1e4) / 1e4)
                        for w in ws:
                            p = w + g
                            k = np.arange(t)
                            xk = c["C"] / 2 + pull + w / 2 + k * p
                            yk = c["F"] / 2 + spec.end_clear + w / 2 + k * p
                            lsum = float(np.sum(4 * (xk + yk)))
                            lwin = t * 2 * c["F"]
                            rows.append(dict(core=cname, f=f, N=N, t=t, B=B, cu=cuname, h=h, g=g, pull=pull, w=w, p=p,
                                             U=U, lsum=lsum, lwin=lwin, lend=lsum - lwin, ylast=float(yk[-1]),
                                             Lr_t=Lr_t, Is=Is))
    return rows


def evaluate_chunk(R, E, topo, seq, sorder, co, spec, cal, cores):
    """Evaluate R structural rows x E extras. R,E are dicts of numpy arrays (R: shape (r,1); E: shape (1,e))."""
    Lw = len(seq) // 2
    L = len(seq)
    s = np.array(seq)
    h = R["h"]; w = R["w"]; p = R["p"]; f = R["f"]; N = R["N"]; t = R["t"]
    # ----- per-row core constants
    Ae = R["Ae"]; Ve = R["Ve"]; le = R["le"]; wh = R["wh"]; Cc = R["Cc"]; Fc = R["Fc"]
    dps = E["dps"]; stag = E["stag"]; shunt = E["shunt"]; bias = E["bias"]; Ln = E["Ln"]
    # ----- LLC operating point
    Lr_t = R["Lr_t"]
    Lm = Ln * Lr_t
    Im_pk = spec.V_op / (4 * Lm * f)
    Ip = np.sqrt(R["Is"] ** 2 + Im_pk ** 2 / 3.0)               # primary rms (load reflected + magnetising)
    Is = R["Is"] + 0 * Ip
    J = Ip / (w * h)
    # ----- stack height / window fit / isolation / shunt
    Hs = L * h + co["n_ps"] * dps + co["n_pp"] * spec.d_pp
    ok = (Hs + spec.stack_margin <= wh) & (t * w + (t - 1) * R["g"] + stag <= R["U"] + 1e-12) & (J <= spec.J_max)
    if spec.enforce_isolation:
        ok &= dps >= spec.dti_min - 1e-12
    ok &= (shunt == 0) | (dps >= spec.t_sh - 1e-12)
    # ----- leakage inductance (energy method, HF drop, shunt, stagger)
    delta = ph.skin_depth(f, spec.T_cu)
    eta = w / p
    D = h * np.sqrt(eta) / delta
    gint = ph.internal_flux_factor(D)
    sfrac = np.minimum(1.0, spec.t_sh / dps)
    gapfac = 1.0 + shunt * sfrac * (spec.mu_sh - 1.0) * spec.shunt_eff
    xb = stag / (t * w + (t - 1) * R["g"])
    sf = stag_corr(topo, xb, cal, "L")
    frf = stag_corr(topo, xb, cal, "FR")

    def Lk(dp):
        G = co["a_ps"] * dp * gapfac + co["a_pp"] * spec.d_pp + co["c_cu"] * h * gint
        return MU0 * G / p * (cal["K_win"] * R["lwin"] + spec.K_end * cal["K_win"] * R["lend"]) * sf
    Lr = Lk(dps)
    Lr_lo = Lk(0.9 * dps); Lr_hi = Lk(1.1 * dps)
    tol_sens = np.maximum(np.abs(Lr_lo - Lr), np.abs(Lr_hi - Lr)) / Lr
    Lr_err = Lr / Lr_t - 1.0
    ok &= np.abs(Lr_err) <= 0.25                                  # keep +-25 % for the relax ladder, flag +-10 % later
    # shunt saturation check: B_sh = mu0*mu_sh*H, H = F_max*I_pk_layer/p
    Fmax = float(np.max(np.abs(co["Fb"])))
    Bsh = MU0 * spec.mu_sh * Fmax * Ip * math.sqrt(2) / p
    ok &= (shunt == 0) | (Bsh <= spec.B_sh_max)
    # ----- core gap and fringing pullback rule
    lg = ph.core_gap_length_fringing(Lm, N, Ae, le, MAT.mu_i, spec.gap_fringe_c)
    z_top = np.where(bias == 0, (wh - Hs) / 2.0, wh - Hs - 0.2e-3)      # copper-to-gap (plate side) vertical distance
    z_top = np.maximum(z_top, 0.2e-3)
    d_frg = np.sqrt(R["pull"] ** 2 + z_top ** 2)
    ok &= d_frg >= 1.0 * lg                                            # hard exclusion
    pen_frac = np.where(d_frg < 2.5 * lg, spec.K_FR * (lg / d_frg) ** 2, 0.0)
    # ----- copper loss (DC + AC per layer via MMF-based Dowell/Ferreira)
    rho = ph.rho_cu(spec.T_cu)
    lsumP = R["lsum"]
    lsumS = R["lsum"] + 8.0 * stag * t                                  # shifted secondary pattern is slightly longer
    Rvia = 1.0e-3
    FRsum = {+1: 0.0, -1: 0.0}
    for i in range(L):
        FRsum[int(s[i])] = FRsum[int(s[i])] + ph.layer_FR(D, co["Ff"][i], co["Fb"][i])
    RP_dc = rho * Lw * lsumP / (w * h) + (Lw - 1) * Rvia
    RS_dc = rho * Lw * lsumS / (w * h) + (Lw - 1) * Rvia
    RP_ac = rho * lsumP / (w * h) * FRsum[1] + (Lw - 1) * Rvia
    RS_ac = rho * lsumS / (w * h) * FRsum[-1] + (Lw - 1) * Rvia
    Pcu_dc = Ip ** 2 * RP_dc + Is ** 2 * RS_dc
    Pcu_ac = (Ip ** 2 * RP_ac + Is ** 2 * RS_ac) * frf * spec.K_loss * np.where(shunt > 0, spec.shunt_loss, 1.0)
    Pfr = Pcu_ac * pen_frac
    FRavg = Pcu_ac / np.maximum(Pcu_dc, 1e-12)
    # ----- core loss (iGSE)
    Bpk = spec.V_flux / (4 * N * f * Ae)
    Pcore = ph.core_loss_density(f, Bpk, co["Pv0"], MAT) * Ve
    Ptot = Pcu_ac + Pfr + Pcore
    # ----- thermal (sealed on-board unit, conduction to a liquid cold plate): dT = Pcore*R_core + Pcu*R_cu above the coolant
    bx = co["A"] + 12e-3
    by = 2 * (R["ylast"] + w / 2 + 2e-3)
    dT = Pcore * spec.R_core_plate + (Pcu_ac + Pfr) * spec.R_cu_plate
    board_cm2 = bx * by * 1e4                                   # PCB footprint (size objective: core volume is fixed = E64)
    # ----- capacitances
    phi = ph.overlap_fraction(stag, t * w + (t - 1) * R["g"])
    lavg = 0.5 * (lsumP + lsumS)
    C_if = ph.plate_C(np.maximum(phi, 0.03) * w * lavg, dps, w, spec.eps_r)      # one adjacent P-S interface (3 % edge-coupling floor)
    Cps = co["n_ps"] * C_if
    dv2 = R["dv2"]                                                              # (r, L-1) energy weights for P-S & same-winding interfaces
    diff = co["diff"]
    Cps_dm = C_if * np.sum(dv2[:, diff], axis=1, keepdims=True)
    # same-winding interfaces: weight (4t^2-1)/(3N^2) (alternating-spiral series connection)
    Cpp_if_P = ph.plate_C(w * lsumP, spec.d_pp, w, spec.eps_r)
    Cpp_if_S = ph.plate_C(w * lsumS, spec.d_pp, w, spec.eps_r)
    wt = (4 * t ** 2 - 1) / (3.0 * N ** 2)
    nppP, nppS = co["npp_P"], co["npp_S"]
    eps_lat = (1 + spec.eps_r) / 2.0
    Clat_P = Lw * (t - 1) * EPS0 * eps_lat * h * (lsumP / t) / R["g"] / N ** 2
    Clat_S = Lw * (t - 1) * EPS0 * eps_lat * h * (lsumS / t) / R["g"] / N ** 2
    Cintra_P = nppP * Cpp_if_P * wt + Clat_P
    Cintra_S = nppS * Cpp_if_S * wt + Clat_S
    Cintra = Cintra_P + Cintra_S                                                # n = 1: primary-referred sum
    z_bot = np.maximum(wh - Hs - z_top, 0.2e-3)
    top_area = w * (lsumP if s[0] > 0 else lsumS); bot_area = w * (lsumP if s[-1] > 0 else lsumS)
    Ct = EPS0 * top_area / z_top; Cb = EPS0 * bot_area / z_bot
    CPc = (Ct if s[0] > 0 else 0.0) + (Cb if s[-1] > 0 else 0.0)
    CSc = (Ct if s[0] < 0 else 0.0) + (Cb if s[-1] < 0 else 0.0)
    Ccore_path = np.where((CPc > 0) & (CSc > 0), CPc * CSc / np.maximum(CPc + CSc, 1e-30), 0.0)   # floating ferrite: series path P-core-S
    Ccm = Cps + Ccore_path
    Ctot = Ccm + Cintra
    Cpar = Cintra + Cps_dm                                                       # parasitic C across the magnetising branch
    SRF = 1.0 / (2 * math.pi * np.sqrt(Lm * np.maximum(Cpar, 1e-15)))
    out = dict(Lr=Lr, Lr_err=Lr_err, tol_sens=tol_sens, Lm=Lm, lg=lg, Im_pk=Im_pk, Ip=Ip, J=J, Hs=Hs, Bpk=Bpk, d_frg=d_frg, pen=pen_frac,
               Pcu_dc=Pcu_dc, Pcu_ac=Pcu_ac, Pfr=Pfr, Pcore=Pcore, Ptot=Ptot, dT=dT, FRavg=FRavg,
               Cps=Cps, Cintra=Cintra, Ccore=Ccore_path, Ccm=Ccm, Ctot=Ctot, Cpar=Cpar, Cps_dm=Cps_dm, SRF=SRF, SRF_ratio=SRF / f,
               Icm=Ccm * spec.dvdt, phi=phi, Bsh=Bsh, board_cm2=board_cm2 + 0 * Ptot)
    shape = np.broadcast(ok, Ptot, Lr).shape
    ok = np.array(np.broadcast_to(ok, shape))
    out = {k: np.broadcast_to(v, shape) for k, v in out.items()}
    return ok, out


def run_sweep(spec=SPEC, verbose=True, chunk=250, topologies=TOPOLOGIES, layers=LAYERS):
    cal = load_cal()
    cores = core_table(spec)
    assert cores, "no allowed core"
    dps_g, stag_g, sh_g, bias_g, ln_g = np.meshgrid(D_PS, STAGGER, SHUNT, BIAS, spec.Ln_list, indexing="ij")
    E = dict(dps=dps_g.ravel()[None, :], stag=stag_g.ravel()[None, :], shunt=sh_g.ravel()[None, :], bias=bias_g.ravel()[None, :], Ln=ln_g.ravel()[None, :])
    frames = []; n_eval = 0
    for topo in topologies:
        for L in layers:
            seq = ph.topology_sequence(topo, L)
            if seq is None:
                continue
            co = ph.topology_coeffs(seq)
            co["Pv0"] = None
            co["npp_P"] = int(sum(1 for i in range(L - 1) if seq[i] == seq[i + 1] == 1))
            co["npp_S"] = int(sum(1 for i in range(L - 1) if seq[i] == seq[i + 1] == -1))
            rows = enumerate_structure(topo, L, spec, cores, cal)
            if not rows:
                continue
            df_rows = pd.DataFrame(rows)
            for sorder in S_ORDER:
                dv2_cache = {}
                for a in range(0, len(df_rows), chunk):
                    sub = df_rows.iloc[a:a + chunk]
                    core_rows = [cores[c] for c in sub["core"]]
                    # group by core to apply core-dependent scalars through arrays
                    R = {k: sub[k].to_numpy(float)[:, None] for k in ("f", "N", "t", "h", "w", "p", "g", "pull", "U", "lsum", "lwin", "lend", "ylast", "Lr_t", "Is", "B")}
                    R["Ae"] = np.array([c["Ae"] for c in core_rows])[:, None]; R["Ve"] = np.array([c["Ve"] for c in core_rows])[:, None]
                    R["le"] = np.array([c["le"] for c in core_rows])[:, None]; R["wh"] = np.array([c["win_h"] for c in core_rows])[:, None]
                    R["Cc"] = np.array([c["C"] for c in core_rows])[:, None]; R["Fc"] = np.array([c["F"] for c in core_rows])[:, None]
                    dv = []
                    for t_, N_ in zip(sub["t"], sub["N"]):
                        key = (int(t_), int(N_))
                        if key not in dv2_cache:
                            dv2_cache[key] = ph.interface_dv2(seq, sorder, int(t_), int(N_))
                        dv.append(dv2_cache[key])
                    R["dv2"] = np.array(dv)
                    # core-dependent constants used as arrays
                    co_arr = dict(co)
                    co_arr["Pv0"] = np.array([c["Pv0"] for c in core_rows])[:, None]
                    co_arr["A"] = np.array([c["A"] for c in core_rows])[:, None]
                    co_arr["H_tot"] = np.array([c["H_tot"] for c in core_rows])[:, None]
                    ok, o = evaluate_chunk(R, E, topo, seq, sorder, co_arr, spec, cal, cores)
                    n_eval += ok.size
                    ok &= (o["dT"] <= spec.dT_max * 1.5)
                    ii, jj = np.nonzero(ok)
                    if ii.size == 0:
                        continue
                    d = {}
                    for k in ("core", "cu"):
                        d[k] = sub[k].to_numpy()[ii]
                    d["f_kHz"] = R["f"][ii, 0] / 1e3; d["N"] = R["N"][ii, 0].astype(int); d["t"] = R["t"][ii, 0].astype(int)
                    d["topo"] = topo; d["sorder"] = sorder; d["L"] = L
                    d["w_mm"] = R["w"][ii, 0] * 1e3; d["pull_mm"] = R["pull"][ii, 0] * 1e3
                    d["d_ps_mm"] = E["dps"][0, jj] * 1e3; d["stag_mm"] = E["stag"][0, jj] * 1e3
                    d["shunt"] = E["shunt"][0, jj].astype(int); d["bias"] = E["bias"][0, jj].astype(int); d["Ln"] = E["Ln"][0, jj]
                    d["Lr_target_uH"] = R["Lr_t"][ii, 0] * 1e6
                    scal = dict(Lr=1e6, Lm=1e6, lg=1e3, Hs=1e3, d_frg=1e3, Cps=1e12, Cintra=1e12, Ccore=1e12, Ccm=1e12, Ctot=1e12, Cpar=1e12, Cps_dm=1e12, SRF=1e-6)
                    for k, v in o.items():
                        d[k] = v[ii, jj] * scal.get(k, 1.0)
                    d["vol_cm3"] = np.array([cores[c]["vol_cm3"] for c in d["core"]])
                    frames.append(pd.DataFrame(d))
            if verbose:
                print(f"  {topo:8s} L={L:2d}: structural rows={len(df_rows):6d}  cumulative kept={sum(len(x) for x in frames)}  evaluated={n_eval:,}", flush=True)
    df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    return df, n_eval


def apply_constraints(df, spec=SPEC, lr_tol=None):
    """Hard-constraint pruning (final, after the loose +-25 % collection)."""
    lr_tol = spec.Lr_tol if lr_tol is None else lr_tol
    m = (df["Lr_err"].abs() <= lr_tol) & (df["SRF_ratio"] >= spec.SRF_min_ratio) & (df["dT"] <= spec.dT_max) & (df["Bpk"] <= spec.B_hard)
    return df[m].copy()


def add_derived(df, spec=SPEC):
    df = df.copy()
    df["eff_pct"] = 100 * spec.P_out / (spec.P_out + df["Ptot"])
    df["oz"] = df["cu"]
    df["Icm_mA"] = df["Icm"] * 1e3
    df["Lr_tol_pct"] = df["tol_sens"] * 100
    df["Lr_err_pct"] = df["Lr_err"] * 100
    df["stack"] = df.apply(lambda r: topo_label(r), axis=1)
    return df


def topo_label(r):
    seq = ph.topology_sequence(r["topo"], int(r["L"]))
    lab = "".join("P" if x > 0 else "S" for x in seq)
    return lab + ("(rev)" if r["sorder"] == "rev" else "") + (f"+d{r['stag_mm']:.0f}" if r["stag_mm"] > 0 else "") + ("+shunt" if r["shunt"] else "")
