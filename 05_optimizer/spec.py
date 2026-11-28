"""Converter specification, core database, material data and sweep grids.
Everything the optimizer assumes lives here so nothing is hidden inside equations.
Items tagged [VERIFY] are assumptions that must be checked against datasheets/standards."""
from dataclasses import dataclass, field
import math
MU0 = 4e-7*math.pi; EPS0 = 8.854e-12

@dataclass
class Spec:
    # ---- converter (400 V-class Indian EV OBC, see 04_docs/DECISIONS.md) ----
    P_out: float = 3300.0          # W rated
    Vo_nom: float = 400.0          # V battery nominal (secondary, n=1)
    V_op: float = 400.0            # V rms-equivalent square-wave amplitude used for magnetizing current
    V_flux: float = 420.0          # V worst-case square-wave amplitude used for flux density
    n_turns_ratio: float = 1.0     # Np:Ns = n:1  (sweep only supports 1.0 at present)
    f_list: tuple = (100e3,120e3,140e3,160e3,180e3,200e3)   # switching = resonant frequency candidates
    # ---- LLC targets derived from FHA (not guessed) ----
    Q_target: float = 0.30         # Zr/Rac at full load; typical OBC 0.25-0.4
    Ln_list: tuple = (5.0,6.5,8.0) # Lm/Lr candidates (sets the core gap)
    Lr_tol: float = 0.10           # +-10 % window around target Lr (evaluated at f_sw incl. HF drop)
    # ---- HARD CONSTRAINT (owner): the transformer must fit in the Ferroxcube E64/10/50 core (+ PLT64/50/5) ----
    cores_allowed: tuple = ("E64/10/50",)
    # ---- Pareto 'sweet spot' weighting (loss, CM capacitance, PCB footprint); loss counts double because efficiency is the main product goal ----
    knee_weights: tuple = (2.0, 1.0, 0.5)
    # ---- hard limits ----
    B_hard: float = 0.30           # T peak (user)  ; B_soft is only reported
    B_soft: float = 0.20
    J_max: float = 16e6            # A/m^2 on Irms of primary (PCB copper, natural convection) [VERIFY IPC-2152]
    dT_max: float = 45.0           # K above coolant  (= T_limit - T_cool, derived in thermal block below)
    SRF_min_ratio: float = 5.0     # SRF >= 5 x f_sw
    dti_min: float = 0.40e-3       # m solid insulation between P and S for reinforced isolation [VERIFY IEC 60664-1/62368-1]
    enforce_isolation: bool = True
    FHA_err_max: float = 0.05      # max no-load gain distortion from winding capacitance
    # ---- thermal / environment ----
    T_cu: float = 110.0            # C  copper temperature for resistivity (hot coolant worst case)
    T_cool: float = 65.0           # C  glycol-water coolant, worst case (owner answer: cold plate, 65 C)
    T_limit: float = 110.0         # C  core/PCB hot-spot limit (3C97 loss minimum ~100 C; FR-4 Tg>=150 C) [VERIFY]
    # sealed IP67 on-board unit: heat leaves by CONDUCTION into the cold plate, no air flow.  Lumped resistances [VERIFY in Icepak]
    R_core_plate: float = 0.30     # K/W  core hot spot -> cold plate (ferrite base 5 mm + 0.75 mm gap pad k~3 W/mK over 64x51 mm)
    R_cu_plate: float = 0.75       # K/W  copper winding -> cold plate (through PCB copper spreading, potting/pad, core base)
    h_conv: float = 40.0           # (unused: kept only for the air-cooled comparison; on-board unit is conduction cooled)
    dvdt: float = 20e9             # V/s switch-node slew for CM current estimate [VERIFY device]
    # ---- manufacturing ----
    eps_r: float = 4.4             # FR-4 at ~200 kHz
    end_clear: float = 1.0e-3      # copper beyond core end (y) clearance
    min_turn_gap: dict = field(default_factory=lambda: {35e-6:0.15e-3, 70e-6:0.20e-3, 105e-6:0.30e-3, 140e-6:0.40e-3})
    d_pp: float = 0.12e-3          # prepreg between same-winding layers
    stack_margin: float = 0.4e-3   # total vertical clearance stack<->core (both sides) [VERIFY assembly]
    # ---- model calibration knobs (see calibrate.py) ----
    K_win: float = 1.0             # window-part leakage correction vs 2D FEM
    K_end: float = 0.43            # end-turn leakage multiplier vs window part  [MEASURED in Maxwell 3D, design #1, converged run]
    gap_fringe_c: float = 347.0    # 1/m: fringing gain F = 1 + c*lg  [Maxwell 3D, designs #1 and #2]
    K_loss: float = 1.53           # Maxwell/analytic winding-loss ratio (gap fringing, end-turn crowding) [single design: re-measure]
    K_stag: float = 1.0
    K_FR: float = 0.3              # fringing penalty coefficient [heuristic, calibrate in Maxwell 3D]
    shunt_eff: float = 0.72        # measured leakage gain / predicted gain for the shunt sheet [Maxwell 3D: 3.4 uH vs 4.7 uH predicted]
    shunt_loss: float = 1.155      # winding-loss multiplier when a shunt sheet is present [Maxwell 3D: 47.8 W vs 41.4 W]
    mu_sh: float = 8.0             # magnetic-shunt relative permeability (ferrite-polymer sheet) [VERIFY]
    t_sh: float = 0.30e-3
    B_sh_max: float = 0.25

SPEC = Spec()

@dataclass
class Material:
    name: str = "3C97"
    mu_i: float = 3000.0
    alpha: float = 1.5             # Steinmetz exponents [VERIFY: fit to Ferroxcube 3C97 curves]
    beta: float = 2.6
    f0: float = 100e3; B0: float = 0.2   # datasheet reference point (sinusoidal, 100 C)
    Bsat: float = 0.34             # T @100C

MAT = Material()

# sweep grids -----------------------------------------------------------------
COPPER = {"1oz":35e-6,"2oz":70e-6,"3oz":105e-6,"4oz":140e-6}
LAYERS = (4,6,8,10,12)
TOPOLOGIES = ("alt","block","shield","sandwich","pairs")  # PSPS.. | PPSS | SPPS | PSSP(P-P-S-S-P-P) | PPSSPPSS
S_ORDER = ("fwd","rev")
D_PS = (0.1e-3,0.2e-3,0.3e-3,0.4e-3,0.6e-3,0.8e-3,1.0e-3,1.4e-3,1.8e-3,2.4e-3,3.0e-3)
STAGGER = (0.0,2.0e-3,4.0e-3)
SHUNT = (0,1)
BIAS = (0,1)       # 0: PCB centred in window, 1: PCB pushed away from the gap (bottom)
PULLBACK = (1.0e-3,2.5e-3,4.0e-3)   # copper setback from centre-leg face
N_MAX = 32
