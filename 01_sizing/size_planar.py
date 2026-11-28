"""First-principles sizing sweep for the 3.3 kW planar transformer (padhihenu).
Every number printed here is an ANALYTICAL ESTIMATE. Items marked VERIFY must be
checked against the Ferroxcube datasheet before they are frozen.
"""
import math
RHO_CU_100C = 2.25e-8
# ---- Core data (E38/8/25 values come from the old docs; VERIFY vs datasheet) ----
CORE = dict(name="E38/8/25+PLT38", Ae=194e-6, Ve=10.2e-6, win_w=10.8e-3, win_h=4.45e-3,
            mlt=0.080)  # mlt: rough, set from real PCB outline later
V      = 420.0    # square-wave amplitude across the winding (1:1, 420 V bus)
P      = 3300.0
I_RMS  = P / V * 1.05          # ~8.25 A incl. magnetizing margin
J_MAX  = 15e6                  # A/m^2 design limit for PCB copper (IPC-2152 style)
BMAX   = 0.20                  # T, hot 3C97/3F36 limit incl. margin (VERIFY curve)
CU     = 70e-6                 # 2 oz
FILL_MAX = 0.30                # copper fill of window that is realistic with PCB dielectric

def steinmetz_kw_m3(f_hz, b):  # placeholder fit used in old docs -> VERIFY vs datasheet curves
    return 0.0085 * (f_hz/1e3)**1.42 * b**2.55 * 1e3

print(f"I_rms={I_RMS:.2f} A, J limit={J_MAX/1e6:.0f} A/mm2 -> conductor area/turn = {I_RMS/J_MAX*1e6:.2f} mm2")
print(f"  (old report: 2 mm x 70 um = 0.14 mm2 -> J = {I_RMS/0.14e-6/1e6:.0f} A/mm2, NOT 11.8)\n")
print(f"{'f kHz':>6} {'N':>3} {'B T':>6} {'Pcore W':>8} {'Pcu W':>7} {'Ptot W':>7} {'eff %':>7} {'Cu fill':>8} {'layers(2oz)':>11}")
for f in (100e3,150e3,200e3,250e3,300e3):
    N = math.ceil(V/(4*f*CORE['Ae']*BMAX))
    B = V/(4*N*f*CORE['Ae'])
    pcore = steinmetz_kw_m3(f,B)*1e3*CORE['Ve']
    area  = I_RMS/J_MAX                              # m2 per conductor
    rdc   = RHO_CU_100C*N*CORE['mlt']/area           # per winding at design J
    pcu   = 2*I_RMS**2*rdc*1.15                      # x1.15 AC factor, rough
    fill  = 2*N*area/(CORE['win_w']*CORE['win_h'])   # 2 windings, one window side counted
    # layers needed if each layer fits one trace of width <= usable window
    width_needed = area/CU                           # m of 2oz copper per turn
    layers_par   = math.ceil(width_needed/ (CORE['win_w']-2e-3) * 1)  # parallel layers per turn if one turn/layer
    layers = 2*N*layers_par
    print(f"{f/1e3:6.0f} {N:3d} {B:6.3f} {pcore:8.1f} {pcu:7.1f} {pcore+pcu:7.1f} {100*P/(P+pcore+pcu):7.2f} {fill*100:7.0f}% {layers:11d}")
print("\nCu fill > ~30 % or layers > ~12 => E38 is too small at that frequency.")
