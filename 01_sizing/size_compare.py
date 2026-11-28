import math
from cores_ferroxcube import CORES
V=420.0; P=3300.0; I=P/V*1.05; J=15e6; BMAX=0.20; CU=70e-6; RHO=2.25e-8
CLR=0.6e-3; DIEL=0.20e-3   # per-side window clearance, dielectric between layers
print(f"I_rms={I:.2f} A  conductor area @15A/mm2 = {I/J*1e6:.2f} mm2 ; 2oz width needed per turn = {I/J/CU*1e3:.1f} mm of copper")
print("Core loss scaled from datasheet max W/set @100kHz/200mT/100C: Pv ~ f^1.5 * B^2.6 (alpha,beta to be validated in Maxwell/PExprt)\n")
print(f"{'core':10}{'f kHz':>6}{'N':>4}{'B T':>6}{'Pcore':>7}{'Pcu':>6}{'Ptot':>6}{'eff%':>7}{'win mm':>8}{'layers need':>12}{'layers fit':>11}  verdict")
for name,c in CORES.items():
    ww=c['win_w']-2*CLR; wh=c['win_h']
    fit=int((wh-0.4e-3)//(CU+DIEL))         # copper layers that fit incl. prepreg
    for f in (100e3,150e3,200e3,250e3):
        N=math.ceil(V/(4*f*c['Ae']*BMAX)); B=V/(4*N*f*c['Ae'])
        pcore=c['Pv100_200']*(f/100e3)**1.5*(B/0.2)**2.6
        A=I/J                                  # m2 per turn
        # layers needed: each layer holds width ww*0.8 of copper; total copper width = 2N*A/CU
        layers=math.ceil(2*N*A/CU/(ww*0.8))
        mlt=2*(c['C']+c['F'])+2*math.pi*ww/2   # rough mean length per turn
        rdc=RHO*N*mlt/A
        pcu=2*I**2*rdc*1.15
        tot=pcore+pcu
        ok = layers<=fit
        print(f"{name:10}{f/1e3:6.0f}{N:4d}{B:6.3f}{pcore:7.1f}{pcu:6.1f}{tot:6.1f}{100*P/(P+tot):7.2f}{ww*1e3:8.1f}{layers:12d}{fit:11d}  {'OK' if ok else 'too many layers'}")
    print()
