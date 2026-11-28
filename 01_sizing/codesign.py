import json, math
from cores_ferroxcube import CORES
c=CORES["E64/10/50"]; V=420.0; P=3300.0; Irms=8.25
R=[r for r in json.load(open("sweep2_results.json")) if 'err' not in r]
def analyse(r,END=2.0,LN=5.0,Bd=0.09):
    N,t,cu,dps,stag,step=r['cfg']
    f=min(200e3,max(100e3,V/(4*N*Bd*c['Ae'])))
    B=V/(4*N*f*c['Ae'])
    fr=r['FR100']+(r['FR200']-r['FR100'])*math.log(f/1e5)/math.log(2)
    Lk=END*r['Lk']; Lm=LN*Lk; AL=Lm/N**2; Im=V/(4*Lm*f)
    Itot=math.sqrt(Irms**2+(Im/math.sqrt(3))**2)
    pcu=2*Itot**2*r['Rdc']*fr
    pcore=c['Pv100_200']*(f/1e5)**1.5*(B/0.2)**2.6
    Zr=2*math.pi*f*Lk; Q=Zr/39.0; Cr=1/((2*math.pi*f)**2*Lk)
    return dict(N=N,t=t,cu=cu*1e6,dps=dps*1e3,stag=stag*1e3,step=step*1e3,L=r['layers'],stack=r['stack']*1e3,J=r['J'],f=f/1e3,B=B,FR=fr,Lk=Lk*1e6,Lm=Lm*1e6,AL=AL*1e9,Im=Im,pcu=pcu,pcore=pcore,tot=pcu+pcore,eff=100*P/(P+pcu+pcore),Cps=r['Cps']*1e12,Q=Q,Cr=Cr*1e9)
A=[analyse(r) for r in R]
def show(rows,title):
    print("\n"+title)
    for a in rows: print(f"N={a['N']:2d} t={a['t']} cu={a['cu']:3.0f} dPS={a['dps']:.1f} stag={a['stag']:.0f} step={a['step']:.1f} L={a['L']:2d} stk={a['stack']:.2f} J={a['J']:4.1f} f={a['f']:3.0f}k B={a['B']:.3f} FR={a['FR']:4.2f} Lk={a['Lk']:5.1f}uH Lm={a['Lm']:5.0f}uH AL={a['AL']:5.0f}nH Im={a['Im']:4.1f}A loss={a['tot']:5.1f}W eff={a['eff']:.2f}% Cps={a['Cps']:4.0f}pF Q={a['Q']:.2f}")
if __name__=='__main__':
    ok=[a for a in A if a['Im']<=7 and a['Cps']<=400 and a['tot']<=32]
    show(sorted(ok,key=lambda a:a['tot'])[:8],"Best total loss (Ln=5, Lk integrated, end-turn factor 2.0, Im<=7A, Cps<=400pF):")
    show(sorted(ok,key=lambda a:a['Cps'])[:5],"Lowest Cps among those:")
    # sensitivity of the top pick to end-turn factor
    best=sorted(ok,key=lambda a:a['tot'])[0]; src=[r for r in R if r['cfg'][0]==best['N'] and r['layers']==best['L'] and abs(r['stack']*1e3-best['stack'])<1e-6 and abs(r['Cps']*1e12-best['Cps'])<1e-3][0]
    for e in (1.0,1.5,2.0,2.5,3.0):
        a=analyse(src,END=e); print(f"end-turn factor {e}: Lk={a['Lk']:.1f}uH Lm={a['Lm']:.0f}uH AL={a['AL']:.0f}nH Im={a['Im']:.1f}A loss={a['tot']:.1f}W")
