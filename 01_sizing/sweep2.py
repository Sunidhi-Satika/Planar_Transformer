import itertools, json, math, time
from multiprocessing import Pool
import explore_layouts as ex
from field2d import *
U=ex.X_HI-ex.X_LO
def make(cfg):
    N,t,cu,dps,stag,step=cfg
    if N%t: return None
    n=N//t; w=(U-(t-1)*0.5e-3-stag-step*(n-1))/t
    if w<2.5e-3: return None
    seq=["P"]*n+["S"]*n; rows=[];cnt={"P":0,"S":0}
    for s in seq:
        pol=1 if s=="P" else -1
        sh=(stag if pol<0 else 0)+step*cnt[s]; cnt[s]+=1
        rows.append([(pol,ex.X_LO+sh+k*(w+0.5e-3),w) for k in range(t)])
    z=[];zc=0
    for i in range(len(rows)):
        if i>0: zc+= dps if rows[i][0][0]!=rows[i-1][0][0] else 0.12e-3
        z.append(zc); zc+=cu
    if zc>4.5e-3: return None
    Jd=ex.I/(w*cu)/1e6
    if Jd>16.5: return None
    return rows,zc,w,Jd
def run(cfg):
    try:
        m=make(cfg)
        if m is None: return None
        rows,stack,w,Jd=m; N,t,cu,dps,stag,step=cfg
        L,st,cd=ex.build("x",len(rows),cu,dps,0.12e-3,rows)
        fr=L.acres(1e5,ex.I)  # screening at 100-200k: re-evaluated below
        fr2=L.acres(2e5,ex.I)
        lk=2*L.leakage()*50.8e-3
        C=L.capacitance(); P=[i for i,c in enumerate(cd) if c['pol']>0]; S=[i for i,c in enumerate(cd) if c['pol']<0]
        cps=sum(-C[i,j]*ex.perim(cd[i]['x0']+cd[i]['w']/2) for i in P for j in S)
        Rdc=sum(ex.perim(c['x0']+c['w']/2)/(c['w']*cu) for c in cd if c['pol']>0)*2.25e-8
        return dict(cfg=cfg,layers=len(rows),stack=stack,J=Jd,FR100=fr,FR200=fr2,Lk=lk,Cps=cps,Rdc=Rdc)
    except Exception as e: return dict(cfg=cfg,err=str(e))
if __name__=="__main__":
    cfgs=list(itertools.product([12,16,20,24],[1,2,3,4,6],[35e-6,70e-6,105e-6],[0.8e-3,1.2e-3,2.0e-3],[0,2e-3,4e-3,6e-3,8e-3],[0,0.2e-3,0.4e-3]))
    cfgs=[c for c in cfgs if make(c) is not None]; print(len(cfgs),"feasible",flush=True); t0=time.time()
    with Pool(14) as p: res=[r for r in p.imap_unordered(run,cfgs,chunksize=2) if r]
    json.dump(res,open("sweep2_results.json","w")); print("done",len(res),time.time()-t0)
