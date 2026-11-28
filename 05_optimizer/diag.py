"""Diagnostic: which hard constraint removes how many candidates (run before trusting an empty result)."""
import numpy as np, pandas as pd
import engine as en, physics as ph
from spec import *
spec=SPEC; cal=en.load_cal(); cores=en.core_table(spec)
dps_g,stag_g,sh_g,bias_g,ln_g=np.meshgrid(D_PS,STAGGER,SHUNT,BIAS,spec.Ln_list,indexing="ij")
E=dict(dps=dps_g.ravel()[None,:],stag=stag_g.ravel()[None,:],shunt=sh_g.ravel()[None,:],bias=bias_g.ravel()[None,:],Ln=ln_g.ravel()[None,:])
for topo,L,so in (("alt",8,"fwd"),("block",8,"rev"),("block",8,"fwd")):
    seq=ph.topology_sequence(topo,L); co=ph.topology_coeffs(seq)
    co["npp_P"]=sum(1 for i in range(L-1) if seq[i]==seq[i+1]==1); co["npp_S"]=sum(1 for i in range(L-1) if seq[i]==seq[i+1]==-1)
    rows=pd.DataFrame(en.enumerate_structure(topo,L,spec,cores,cal)); sub=rows
    c=list(cores.values())[0]
    R={k:sub[k].to_numpy(float)[:,None] for k in ("f","N","t","h","w","p","g","pull","U","lsum","lwin","lend","ylast","Lr_t","Is","B")}
    for k,kk in (("Ae","Ae"),("Ve","Ve"),("le","le"),("wh","win_h"),("Cc","C"),("Fc","F")): R[k]=np.full((len(sub),1),c[kk])
    R["dv2"]=np.array([ph.interface_dv2(seq,so,int(t),int(N)) for t,N in zip(sub["t"],sub["N"])])
    ca=dict(co); ca["Pv0"]=np.full((len(sub),1),c["Pv0"]); ca["A"]=np.full((len(sub),1),c["A"]); ca["H_tot"]=np.full((len(sub),1),c["H_tot"])
    ok,o=en.evaluate_chunk(R,E,topo,seq,so,ca,spec,cal,cores)
    n=ok.size
    print(f"\n{topo} L={L} {so}: {len(sub)} structural rows x {E['dps'].size} extras = {n:,}")
    print(" pass loose (window,stack,iso,J,Lr+-25%,fringe):",int(ok.sum()))
    print(" Lr/Lr_target percentiles (all):",np.percentile(o['Lr']/R['Lr_t']*np.ones_like(o['Lr']),[5,25,50,75,95]).round(2))
    print(" Ptot percentiles W:",np.percentile(o['Ptot'],[5,50,95]).round(1)," dT 50%:",np.percentile(o['dT'],50).round(1))
    print(" SRF ratio 50% :",np.percentile(o['SRF_ratio'],50).round(1)," Cpar pF 50%:",np.percentile(o['Cpar'],50).round(0)*1e12)
