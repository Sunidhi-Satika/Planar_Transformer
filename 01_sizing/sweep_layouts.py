import itertools, json, math, sys, time
from multiprocessing import Pool
import explore_layouts as ex
from field2d import *
U=ex.X_HI-ex.X_LO
def make(cfg):
    t,cu,order,dps,dpp,stag,step=cfg
    n=12//t
    w=(U-(t-1)*0.5e-3-stag)/t
    if w<2.5e-3: return None
    seq=[]
    if order=="alt": seq=["P","S"]*n
    elif order=="PS": seq=["P"]*n+["S"]*n
    elif order=="SPPS": h=n//2; seq=["S"]*h+["P"]*n+["S"]*(n-h)
    elif order=="PSSP": h=n//2; seq=["P"]*h+["S"]*n+["P"]*(n-h)
    elif order=="pairs":
        if n%2: return None
        seq=(["P"]*2+["S"]*2)*(n//2)
    rows=[]; cnt={"P":0,"S":0}
    for i,s in enumerate(seq):
        pol=1 if s=="P" else -1
        sh=(stag if pol<0 else 0)+step*cnt[s]; cnt[s]+=1
        if sh+t*w+(t-1)*0.5e-3>U+1e-9: return None
        rows.append([(pol,ex.X_LO+sh+k*(w+0.5e-3),w) for k in range(t)])
    # layer spacing by polarity change
    L=len(rows)
    z=[];zc=0
    for i in range(L):
        if i>0: zc+= dps if rows[i][0][0]!=rows[i-1][0][0] else dpp
        z.append(zc); zc+=cu
    stack=zc
    if stack>4.5e-3: return None
    Jd=ex.I/(w*cu)/1e6
    if Jd>16.5: return None
    return rows,stack,w,Jd
def run(cfg):
    try:
        m=make(cfg)
        if m is None: return None
        rows,stack,w,Jd=m; t,cu,order,dps,dpp,stag,step=cfg
        L,st,cd=ex.build("x",len(rows),cu,dps,dpp,rows)
        fr=L.acres(ex.F,ex.I); lk=2*L.leakage()*50.8e-3
        C=L.capacitance(); P=[i for i,c in enumerate(cd) if c['pol']>0]; S=[i for i,c in enumerate(cd) if c['pol']<0]
        cps=sum(-C[i,j]*ex.perim(cd[i]['x0']+cd[i]['w']/2) for i in P for j in S)
        Rdc=sum(ex.perim(c['x0']+c['w']/2)/(c['w']*cu) for c in cd if c['pol']>0)*2.25e-8
        return dict(cfg=cfg,layers=len(rows),stack=stack,J=Jd,FR=fr,Lk=lk,Cps=cps,Rdc=Rdc,Pcu=2*ex.I**2*Rdc*fr)
    except Exception as e:
        return dict(cfg=cfg,err=str(e))
if __name__=="__main__":
    cfgs=list(itertools.product([1,2,3,4],[35e-6,70e-6,105e-6,140e-6],["alt","PS","SPPS","PSSP","pairs"],[0.4e-3,0.8e-3,1.2e-3],[0.12e-3],[0.0,2.0e-3,4.0e-3],[0.0,0.5e-3]))
    cfgs=[c for c in cfgs if make(c) is not None]
    print(len(cfgs),"feasible configs",flush=True); t0=time.time()
    with Pool(14) as p: res=[r for r in p.imap_unordered(run,cfgs,chunksize=2) if r]
    json.dump(res,open("sweep_results.json","w")); print("done",len(res),"in",time.time()-t0,"s")
