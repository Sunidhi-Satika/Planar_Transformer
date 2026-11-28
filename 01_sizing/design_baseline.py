"""padhihenu baseline design: 3.3 kW, 400 V-class Indian EV OBC planar transformer.
All inputs at top; every derived number is computed. Run: python design_baseline.py"""
import math, json
from cores_ferroxcube import CORES
c = CORES["E64/10/50"]
# ---------------- inputs ----------------
V=420.0; P=3300.0; F=200e3; N=12              # volts (square-wave worst case), watts, Hz, turns/winding
I=P/V*1.05                                     # 8.25 A rms
AL=1000e-9                                     # nH/N^2 gapped part (E64/10/50 ...-A1000, VERIFY 3C97 availability)
LAYERS=8; CU=105e-6; TPL=3                     # 8 layers, 3 oz, 3 turns per layer -> 4P + 4S layers x 3 = 12 turns each
W_TR=6.0e-3; GAP_TR=0.5e-3                     # trace width, spacing between turns on a layer
D_PS=0.40e-3; D_SKIN=0.20e-3                   # P-S dielectric (reinforced target), outer prepreg to surface
CL_LEG=0.4e-3+0.6e-3                           # PCB cutout over centre leg + copper-to-hole
RHO=2.25e-8; MU0=4e-7*math.pi; EPS=4.4
# ---------------- geometry ----------------
x0 = c['C']/2 + CL_LEG + W_TR/2
xs = [x0 + k*(W_TR+GAP_TR) for k in range(TPL)]                  # turn centrelines in window (x)
ys = [c['F']/2 + 1.0e-3 + W_TR/2 + k*(W_TR+GAP_TR) for k in range(TPL)]  # end-turn half-lengths (y)
x_edge = xs[-1] + W_TR/2; x_limit = c['C']/2 + c['win_w'] - 0.4e-3 - 0.6e-3
turn_len = [4*(x+y) for x,y in zip(xs,ys)]
L_layer = sum(turn_len); L_wind = L_layer*(N//TPL)
A = W_TR*CU
J = I/A
Rdc = RHO*L_wind/A
xi = CU/math.sqrt(RHO/(math.pi*F*MU0))
FR = xi*((math.sinh(2*xi)+math.sin(2*xi))/(math.cosh(2*xi)-math.cos(2*xi)))  # m=1 (full interleave)
Pcu = 2*I**2*Rdc*FR
B = V/(4*N*F*c['Ae'])
Pcore = c['Pv100_200']*(F/100e3)**1.5*(B/0.2)**2.6
Lm = AL*N**2; Im_pk = V/(4*Lm*F)
lg = MU0*N**2*c['Ae']/Lm                       # equivalent total gap (centre-leg), ignoring fringing
stack = LAYERS*CU + (LAYERS-1)*D_PS + 2*D_SKIN
Llk = MU0*(LAYERS-1)*(D_PS+2*CU/3)*L_layer/W_TR   # all interfaces P-S, primary-referred, Rogowski
Cps = (LAYERS-1)*EPS*8.854e-12*(TPL*W_TR*L_layer/TPL)/D_PS
print(f"Core E64/10/50 3C97, f={F/1e3:.0f} kHz, N={N}:{N}, {LAYERS} layers x {CU*1e6:.0f}um, {TPL} turns/layer")
print(f"  B_pk            = {B:.3f} T  (Bsat 0.34 T hot) -> margin {0.34/B:.1f}x")
print(f"  Lm = AL*N^2     = {Lm*1e6:.0f} uH, magnetising Ipk = {Im_pk:.2f} A, equiv gap ~{lg*1e3:.2f} mm")
print(f"  Trace {W_TR*1e3:.1f} mm x {CU*1e6:.0f} um -> J = {J/1e6:.1f} A/mm2 at {I:.2f} A")
print(f"  Turn x-edge {x_edge*1e3:.1f} mm vs limit {x_limit*1e3:.1f} mm -> {'OK' if x_edge<=x_limit else 'COLLIDES'}")
print(f"  Wind length {L_wind:.2f} m, Rdc = {Rdc*1e3:.0f} mOhm/winding, Dowell xi={xi:.2f} FR={FR:.3f}")
print(f"  Pcu = {Pcu:.1f} W   Pcore = {Pcore:.1f} W   total = {Pcu+Pcore:.1f} W  -> eff {100*P/(P+Pcu+Pcore):.2f} %")
print(f"  PCB stack = {stack*1e3:.2f} mm vs window {c['win_h']*1e3:.2f} mm -> {'OK' if stack<=c['win_h']-0.4e-3 else 'TOO THICK'}")
print(f"  Leakage (primary-ref, est.) = {Llk*1e6:.2f} uH   -> external Lr needed for LLC")
print(f"  Inter-winding C (est., worst case all overlap) = {Cps*1e12:.0f} pF  <-- HIGH, check in Q3D")
print(f"  Board size approx {2*(ys[-1]+W_TR/2+2e-3)*1e3:.0f} x {2*(c['C']/2+c['win_w']+6e-3)*1e3:.0f} mm")
json.dump(dict(N=N,F=F,xs=xs,ys=ys,W_TR=W_TR,CU=CU,LAYERS=LAYERS,D_PS=D_PS,stack=stack,Lm=Lm,B=B,Pcu=Pcu,Pcore=Pcore,Rdc=Rdc,Llk=Llk,Cps=Cps),open("baseline.json","w"),indent=1)
