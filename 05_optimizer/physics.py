"""Analytical physics models for a planar LLC transformer (all vectorised over numpy arrays).
Equation provenance:
  [Dowell66]   P.L. Dowell, "Effects of eddy currents in transformer windings", Proc. IEE 113(8), 1966.
  [Ferreira94] J.A. Ferreira, "Improved analytical modelling of conductive losses in magnetic components", IEEE TPE 9(1), 1994.
  [Rogowski]   energy-method leakage inductance (Hurley & Wolfle, Transformers and Inductors for Power Electronics).
  [iGSE]       K. Venkatachalam et al., "Accurate prediction of ferrite core loss with nonsinusoidal waveforms", COMPEL 2002.
  [HuSullivan] fringing-field loss near gaps, IEEE PESC 2001 (used only as a decay law; coefficient is a heuristic).
  [Biela]      energy-based winding capacitance, Biela & Kolar, EPE 2005; Massarini & Kazimierczuk, IEEE TPE 1997.
"""
import numpy as np
import math
from spec import MU0, EPS0

# E-half height (datasheet dimension D) of the cores in cores_ferroxcube.py
CORE_D = {"E38/8/25": 8.26e-3, "E43/10/28": 9.5e-3, "E58/11/38": 10.5e-3, "E64/10/50": 10.2e-3}


# ------------------------------------------------------------------ copper / skin effect
def rho_cu(T):
    """Copper resistivity at temperature T [C]."""
    return 1.72e-8 * (1 + 0.00393 * (T - 20.0))


def skin_depth(f, T):
    """delta = sqrt(rho / (pi f mu0))."""
    return np.sqrt(rho_cu(T) / (math.pi * f * MU0))


def _AB(D):
    """A=(sinh2D+sin2D)/(cosh2D-cos2D) and B=(sinhD cosD + coshD sinD)/(cosh2D-cos2D), clipped for numerical safety."""
    D = np.clip(np.asarray(D, float), 1e-6, 15.0)
    den = np.cosh(2 * D) - np.cos(2 * D)
    A = (np.sinh(2 * D) + np.sin(2 * D)) / den
    B = (np.sinh(D) * np.cos(D) + np.cosh(D) * np.sin(D)) / den
    return A, B


def layer_FR(D, F1, F2):
    """AC/DC resistance factor of ONE layer whose two faces see MMF F1, F2 (units of layer current).
    [Ferreira94] 1-D solution:  FR = D*[(F1^2+F2^2)*A - 4*F1*F2*B] / (F2-F1)^2
    D = h*sqrt(eta)/delta with eta = trace width / pitch (Dowell porosity factor).
    A lone layer (F1=0, F2=1) gives the pure skin-effect factor; stacking m same-direction layers gives the m^2 proximity penalty."""
    A, B = _AB(D)
    return D * ((F1 ** 2 + F2 ** 2) * A - 4 * F1 * F2 * B) / (F2 - F1) ** 2


def dowell_block(D, m):
    """Classic Dowell formula for a block of m layers (zero MMF at one boundary). Used only by the unit test."""
    A, _ = _AB(D)
    D = np.clip(np.asarray(D, float), 1e-6, 15.0)
    C = (np.sinh(D) - np.sin(D)) / (np.cosh(D) + np.cos(D))
    return D * (A + 2.0 * (m ** 2 - 1) / 3.0 * C)


def internal_flux_factor(D):
    """High-frequency drop of the INTERNAL (inside-copper) leakage energy:
       L_int(f)/L_int(0) = 3/(2D) * (sinh2D - sin2D)/(cosh2D - cos2D)  -> 1 as D->0 , ~3/(2D) when D>>1.
    Eddy currents expel flux from the copper, so the h/3 term of the Rogowski formula decays with frequency."""
    D = np.clip(np.asarray(D, float), 1e-6, 15.0)
    r = 3.0 / (2 * D) * (np.sinh(2 * D) - np.sin(2 * D)) / (np.cosh(2 * D) - np.cos(2 * D))
    return np.where(D < 0.02, 1.0, r)


# ------------------------------------------------------------------ topology: MMF profile of a layer sequence
def topology_sequence(topo, L):
    """Polarity list (+1 primary, -1 secondary), top->bottom, or None if the layer count is incompatible with the topology."""
    h = L // 2
    if topo == "alt":
        return [1 if i % 2 == 0 else -1 for i in range(L)]          # P-S-P-S ... (fully interleaved)
    if topo == "block":
        return [1] * h + [-1] * h                                    # P-P-S-S (non-interleaved)
    if L % 4:
        return None
    q = L // 4
    if topo == "shield":
        return [-1] * q + [1] * h + [-1] * q                         # S-P-P-S (outer secondary shield)
    if topo == "sandwich":
        return [1] * q + [-1] * h + [1] * q                          # P-P-S-S-P-P (split primary)
    if topo == "pairs":
        return [1, 1, -1, -1] * q                                    # PPSS PPSS ... (partial interleave)
    return None


def mmf_profile(seq):
    """MMF at the front/back face of every layer in units of the layer current (zero outside the stack: core plates ~ infinite mu)."""
    s = np.array(seq, float)
    Fb = np.cumsum(s)
    return Fb - s, Fb


def topology_coeffs(seq):
    """Geometry-independent coefficients of the leakage-energy integral and interface counts for a stack order."""
    Ff, Fb = mmf_profile(seq)
    s = np.array(seq)
    Fif = Fb[:-1]
    diff = s[:-1] != s[1:]
    return dict(Ff=Ff, Fb=Fb, a_ps=float(np.sum(Fif[diff] ** 2)), a_pp=float(np.sum(Fif[~diff] ** 2)),
                c_cu=float(np.sum((Ff ** 2 + Ff * Fb + Fb ** 2) / 3.0)), n_ps=int(diff.sum()), n_pp=int((~diff).sum()),
                diff=diff, L=len(seq))


def ring_index(a, j, t):
    """Path ordinal of ring j (0 = outer) in winding layer #a when consecutive layers spiral in/out alternately (keeps one winding sense)."""
    return a * t + (j if a % 2 == 0 else t - 1 - j)


def interface_dv2(seq, sorder, t, N):
    """For each adjacent layer pair: mean over rings of ((idx_i - idx_j)/N)^2 = (turn-to-turn voltage difference / winding voltage)^2.
    Primary ordinals ascend top->bottom; secondary ascends top->bottom ('fwd') or bottom->top ('rev').
    'rev' lets the highest-potential secondary turns face the highest-potential primary turns (cuts differential-mode energy)."""
    L = len(seq)
    ordP = [i for i in range(L) if seq[i] > 0]
    ordS = [i for i in range(L) if seq[i] < 0]
    if sorder == "rev":
        ordS = ordS[::-1]
    ordinal = {}
    for k, i in enumerate(ordP):
        ordinal[i] = k
    for k, i in enumerate(ordS):
        ordinal[i] = k
    out = []
    for i in range(L - 1):
        ia = np.array([ring_index(ordinal[i], j, t) for j in range(t)])
        ib = np.array([ring_index(ordinal[i + 1], j, t) for j in range(t)])
        out.append(float(np.mean(((ia - ib) / N) ** 2)))
    return np.array(out)


# ------------------------------------------------------------------ core loss (iGSE for triangular flux = square-wave voltage)
def igse_k_i(alpha, beta, k_hz):
    """[iGSE] k_i = k / ((2pi)^(alpha-1) * Int_0^2pi |cos th|^alpha 2^(beta-alpha) d th)."""
    th = np.linspace(0, 2 * math.pi, 20001)
    I = np.trapezoid(np.abs(np.cos(th)) ** alpha, th) * 2 ** (beta - alpha)
    return k_hz / ((2 * math.pi) ** (alpha - 1) * I)


def core_loss_density(f, Bpk, Pv0_Wm3, mat):
    """Steinmetz k from the datasheet point (f0, B0, Pv0, sinusoidal), then iGSE for a 50 % triangular flux:
       P_v = k_i (2 f dB)^alpha dB^(beta-alpha) with dB = 2 Bpk.   Result in W/m3."""
    k_hz = Pv0_Wm3 / (mat.f0 ** mat.alpha * mat.B0 ** mat.beta)
    ki = igse_k_i(mat.alpha, mat.beta, k_hz)
    dB = 2 * Bpk
    return ki * (2 * f * dB) ** mat.alpha * dB ** (mat.beta - mat.alpha)


def core_gap_length(Lm, N, Ae, le, mu_i):
    """Equivalent total centre-leg gap giving magnetising inductance Lm (no fringing):  lg = mu0 N^2 Ae/Lm - le/mu_i."""
    return np.maximum(MU0 * N ** 2 * Ae / Lm - le / mu_i, 0.0)


def core_gap_length_fringing(Lm, N, Ae, le, mu_i, c_fr=347.0):
    """Gap needed for Lm INCLUDING fringing.  Maxwell 3D (2 designs) shows the fringing gain F = 1 + c*lg with c = 347 /m
    (1.26x at 0.755 mm, 1.43x at 1.23 mm).  Solve  Lm = mu0 N^2 Ae F(lg) / (lg + le/mu_i)  by fixed-point iteration."""
    lg = core_gap_length(Lm, N, Ae, le, mu_i)
    for _ in range(40):
        F = 1.0 + c_fr * lg
        lg = np.maximum(MU0 * N ** 2 * Ae * F / Lm - le / mu_i, 0.0)
    return lg


# ------------------------------------------------------------------ capacitances
def plate_C(area, d, w, eps_r):
    """Parallel plate + empirical edge fringing (1+0.6 d/w); checked against the 2D electrostatic solver (120 pF -> 137 pF)."""
    return EPS0 * eps_r * area / d * (1.0 + 0.6 * d / w)


def overlap_fraction(stag, Wb):
    """Fraction of the facing area that overlaps when the whole secondary group is shifted sideways by 'stag'
    relative to the primary group (both groups have breadth Wb = t*w + (t-1)*g).  (Checked against the 2D electrostatic solver.)"""
    return np.clip(np.maximum(0.0, Wb - stag) / Wb, 0.0, 1.0)


# ------------------------------------------------------------------ LLC / FHA
def fha_gain_noload(f, Lr, Lm, Cr, Cpar):
    """No-load FHA gain |Zm/(Zm + jwLr + 1/jwCr)| with Zm = jwLm || 1/(jwCpar)."""
    w = 2 * math.pi * f
    Zm = 1 / (1 / (1j * w * Lm) + 1j * w * Cpar)
    return np.abs(Zm / (Zm + 1j * w * Lr + 1 / (1j * w * Cr)))


def fha_distortion(fr, Lr, Lm, Cpar):
    """Max relative change of the no-load gain curve (0.6 fr .. 2 fr) caused by the parasitic capacitance (arrays allowed)."""
    Cr = 1 / ((2 * math.pi * fr) ** 2 * Lr)
    err = 0.0
    for ratio in np.linspace(0.6, 2.0, 57):
        f = ratio * fr
        g0 = fha_gain_noload(f, Lr, Lm, Cr, 0.0)
        g1 = fha_gain_noload(f, Lr, Lm, Cr, Cpar)
        err = np.maximum(err, np.abs(g1 - g0) / g0)
    return err
