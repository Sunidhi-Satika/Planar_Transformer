import math
from cores_ferroxcube import CORES
V=420.0; P=3300.0; I=P/V*1.05; J=15e6; CU=70e-6; RHO=2.25e-8; CLR=0.6e-3; DIEL=0.20e-3
rows=[]
for name,c in CORES.items():
    ww=c['win_w']-2*CLR; fit=int((c['win_h']-0.4e-3)//(CU+DIEL))
    for f in range(100_000,210_000,10_000):
        for N in range(3,40):
            B=V/(4*N*f*c['Ae'])
            if B>0.25: continue
            pcore=c['Pv100_200']*(f/100e3)**1.5*(B/0.2)**2.6
            A=I/J; layers=math.ceil(2*N*A/CU/(ww*0.8))
            if layers>fit: continue
            mlt=2*(c['C']+c['F'])+math.pi*ww
            pcu=2*I**2*RHO*N*mlt/A*1.15
            rows.append((pcore+pcu,name,f/1e3,N,B,pcore,pcu,layers,fit))
for name in CORES:
    best=sorted(r for r in rows if r[1]==name)[:4]
    print(name)
    for t,_,f,N,B,pc,pu,L,fit in best:
        print(f"   {f:4.0f} kHz N={N:2d} B={B:.3f}T core={pc:5.1f}W cu={pu:5.1f}W total={t:5.1f}W eff={100*P/(P+t):.2f}%  layers {L}/{fit}")
