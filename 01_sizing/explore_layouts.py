import math, sys, numpy as np
from field2d import *
F=200e3; I=8.25; LEN_WIN=2*50.8e-3
X_LO=1.0e-3; X_HI=WIN_W-1.0e-3          # usable copper x-range (from centre-leg face)
def perim(xc): return 8*(xc+5.1e-3)+81.2e-3   # turn perimeter from column position (abs x = xc + C/2)
def build(name, layers, cu, d_ps, d_pp, rows):
    """rows[layer] = list of (pol,x0,w). Layer order top..bottom. d between layers chosen by polarity change."""
    z=[]; zc=0
    for i in range(layers):
        if i>0:
            prev=set(p for p,_,_ in rows[i-1]); cur=set(p for p,_,_ in rows[i])
            zc+= d_ps if prev!=cur or len(cur)>1 else d_pp
        z.append(zc); zc+=cu
    stack=zc; zoff=(WIN_H-stack)/2
    z=[round((v+zoff)/DZ)*DZ for v in z]
    conds=[dict(layer=i,pol=p,x0=round(x0/DX)*DX,w=round(w/DX)*DX) for i,r in enumerate(rows) for p,x0,w in r]
    L=Layout(conds,cu,z,zb=(zoff,zoff+stack)); return L,stack,conds
def report(name,L,stack,conds,cu):
    ac=L.acres(F,I); Lk=2*L.leakage()*50.8e-3
    C=L.capacitance(); P=[i for i,c in enumerate(conds) if c['pol']>0]; S=[i for i,c in enumerate(conds) if c['pol']<0]
    cps=0
    for i in P:
        for j in S: cps+= -C[i,j]*perim(conds[i]['x0']+conds[i]['w']/2)  # F (3D est.)
    Jd=max(I/(c['w']*cu) for c in conds)/1e6
    Rdc=sum(perim(c['x0']+c['w']/2)/(c['w']*cu) for c in conds if c['pol']>0)*2.25e-8
    print(f"{name:34s} layers={max(c['layer'] for c in conds)+1:2d} stack={stack*1e3:4.2f}mm J={Jd:5.1f}A/mm2 Rdc={Rdc*1e3:5.0f}mOhm FR={ac:5.2f} Lsc(win)={Lk*1e6:5.2f}uH Cps={cps*1e12:6.0f}pF")
    return dict(FR=ac,Lk=Lk,Cps=cps,J=Jd,Rdc=Rdc)
def regular(t=3,w=6.0e-3,gap=0.5e-3,layers=8,cu=105e-6,stagger=0.0):
    rows=[]
    for i in range(layers):
        pol=+1 if i%2==0 else -1; sh=stagger if pol<0 else 0
        rows.append([(pol,X_LO+sh+k*(w+gap),w) for k in range(t)])
    return rows
def bands(layers,w,gapPS,cu,step=0.0,t=1):
    """each layer: P band at inner side, S band at outer side (side by side, no P-S vertical overlap); optional conical step per layer"""
    rows=[]
    for i in range(layers):
        sh=step*i
        P=[(+1,X_LO+sh+k*(w+0.4e-3),w) for k in range(t)]
        s0=X_LO+sh+t*(w+0.4e-3)-0.4e-3+gapPS
        S=[(-1,s0+k*(w+0.4e-3),w) for k in range(t)]
        rows.append(P+S)
    return rows
def alt(layers,w,gapPS,cu,t=2):
    rows=[]
    for i in range(layers):
        r=[];x=X_LO
        for k in range(t):
            r.append((+1,x,w)); x+=w+gapPS
            r.append((-1,x,w)); x+=w+gapPS
        rows.append(r)
    return rows
if __name__=="__main__":
    out=[]
    # 1) regular baseline (check solver against hand calc: FR~1.0, Lk~0.4-0.5uH, Cps~2.5nF)
    cu=105e-6
    L,st,cd=build("A",8,cu,0.40e-3,0.40e-3,regular()); out.append(("A regular PSPS 8L/3oz",report("A regular PSPS 8L/3oz",L,st,cd,cu)))
    L,st,cd=build("B",8,cu,0.40e-3,0.40e-3,regular(w=4.8e-3,gap=0.6e-3,stagger=2.7e-3)); out.append(("B staggered PSPS",report("B regular, S shifted 2.7mm",L,st,cd,cu)))
    # 2) side-by-side bands, 12 layers, 1 turn/layer/winding
    for step in (0.0,0.3e-3,0.6e-3):
        w=(X_HI-X_LO-1.0e-3-11*step)/2
        rows=bands(12,w,1.0e-3,cu,step=step)
        L,st,cd=build("C",12,cu,0.15e-3,0.15e-3,rows); report(f"C bands 12L w={w*1e3:.1f} step={step*1e3:.1f}mm",L,st,cd,cu)
    # 3) alternating P S P S columns, 6 layers, 4oz
    cu4=140e-6; w=(X_HI-X_LO-3*1.0e-3)/4
    L,st,cd=build("D",6,cu4,0.15e-3,0.15e-3,alt(6,w,1.0e-3,cu4)); report(f"D alt PSPS cols 6L 4oz w={w*1e3:.1f}",L,st,cd,cu4)
