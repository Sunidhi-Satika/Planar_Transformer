"""2D window cross-section screening solver for planar-transformer layouts (padhihenu).
Computes, per layout: leakage (short-circuit) inductance, AC/DC resistance ratio, winding-to-winding capacitance.
Screening tool only: 3D end-turn/gap-fringing effects are NOT included -> confirm in Maxwell 3D + Q3D."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, math
MU0=4e-7*math.pi; E0=8.854e-12
WIN_W=21.8e-3; WIN_H=5.1e-3; DX=0.1e-3; DZ=0.035e-3
NX=int(round(WIN_W/DX)); NZ=int(round(WIN_H/DZ))
def lap_matrix(eps=None, nx=NX, nz=NZ):
    """Neumann 5-pt stiffness K (positive semidef). eps: per-cell permittivity (harmonic mean on faces)."""
    idx=np.arange(nx*nz).reshape(nx,nz); rows=[];cols=[];vals=[]
    for ax,(h1,h2) in enumerate(((DZ/DX,0),(DX/DZ,0))):
        a=idx[:-1,:] if ax==0 else idx[:,:-1]; b=idx[1:,:] if ax==0 else idx[:,1:]
        a=a.ravel(); b=b.ravel()
        if eps is None: w=np.full(a.shape,h1)
        else:
            ea=eps.ravel()[a]; eb=eps.ravel()[b]; w=h1*2*ea*eb/(ea+eb)
        rows+= [a,b,a,b]; cols+=[a,b,b,a]; vals+=[w,w,-w,-w]
    return sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(nx*nz,nx*nz))
class Layout:
    def __init__(s,conds,cu,z0s,board=(0.4e-3,WIN_W-0.4e-3),zb=None):
        """conds: list of dict(layer, pol(+1 P/-1 S), x0, w) in metres from centre-leg face; z0s: z of each layer bottom."""
        s.c=conds; s.cu=cu; s.z0s=z0s; s.board=board; s.zb=zb
        s.masks=[]
        for c in conds:
            m=np.zeros((NX,NZ),bool)
            i0=int(round(c['x0']/DX)); i1=int(round((c['x0']+c['w'])/DX))
            k0=int(round(z0s[c['layer']]/DZ)); k1=int(round((z0s[c['layer']]+cu)/DZ))
            m[i0:i1,k0:k1]=True; s.masks.append(m)
        ov=np.zeros((NX,NZ),int)
        for m in s.masks: ov+=m
        assert ov.max()<=1,"conductor overlap"
        s.area=[m.sum()*DX*DZ for m in s.masks]
    def leakage(s,I=1.0):
        J=np.zeros((NX,NZ))
        for m,c,a in zip(s.masks,s.c,s.area): J[m]=c['pol']*I/a
        K=lap_matrix()/1.0     # note: dz/dx scaling already => K acts on A: -lap*dx*dz
        rhs=(MU0*J*DX*DZ).ravel()
        K=K.tolil(); K[0,:]=0; K[0,0]=1; rhs[0]=0; K=K.tocsr()
        A=spl.spsolve(K,rhs)
        Wp=0.5*np.sum(A*(J*DX*DZ).ravel())   # J.A energy per unit length (J A dV/2)
        return 2*Wp/I**2                      # H per metre of straight window length
    def acres(s,f,Irms=1.0):
        w=2*math.pi*f; sig=1/2.25e-8; N=NX*nz if False else NX*NZ
        K=lap_matrix(); cond=np.zeros(N,bool); idxs=[]
        for m in s.masks: ii=np.flatnonzero(m.ravel()); idxs.append(ii); cond[ii]=True
        nk=len(idxs); dA=DX*DZ
        D=sp.diags(np.where(cond,1j*w*sig*MU0*dA,0)).tocsr()   # scaled by mu0
        top=(K+D).tocsr().astype(complex)
        Cg=sp.lil_matrix((N,nk),dtype=complex)
        for k,ii in enumerate(idxs): Cg[ii,k]=-MU0*sig*dA
        Rw=sp.lil_matrix((nk,N),dtype=complex)
        for k,ii in enumerate(idxs): Rw[k,ii]=-1j*w*sig*dA
        Dg=sp.diags([sig*dA*len(ii) for ii in idxs]).astype(complex)
        M=sp.bmat([[top,Cg.tocsr()],[Rw.tocsr(),Dg]],format='csc')
        Ipk=Irms*math.sqrt(2); rhs=np.zeros(N+nk,complex)
        rhs[N:]=[c['pol']*Ipk for c in s.c]
        # pin gauge: add tiny diagonal on one non-conductor cell to remove nullspace
        M=M+sp.diags([1e-12]*(N+nk),format='csc')
        x=spl.spsolve(M,rhs); A=x[:N]; g=x[N:]
        P=0.0; Pdc=0.0
        for k,ii in enumerate(idxs):
            Jk=sig*(-1j*w*A[ii]+g[k]); P+=0.5*np.sum(abs(Jk)**2)/sig*dA
            Pdc+=0.5*(Ipk/ s.area[k])**2/sig*s.area[k]
        return P/Pdc
    def capacitance(s,epsr=4.4):
        eps=np.ones((NX,NZ)); 
        zb0,zb1=s.zb; i0=int(round(s.board[0]/DX)); i1=int(round(s.board[1]/DX))
        eps[i0:i1,int(round(zb0/DZ)):int(round(zb1/DZ))]=epsr
        K=lap_matrix(eps)*E0; N=NX*NZ
        cond=np.zeros(N,bool); grp=[]
        for m in s.masks: ii=np.flatnonzero(m.ravel()); grp.append(ii); cond[ii]=True
        f=np.flatnonzero(~cond); c=np.flatnonzero(cond); K=K.tocsr()
        Kff=K[f][:,f].tocsc(); Kfc=K[f][:,c]; Kcc=K[c][:,c]; Kcf=K[c][:,f]
        pos={g:i for i,g in enumerate(c)}; nk=len(grp)
        V=np.zeros((len(c),nk))
        for k,ii in enumerate(grp):
            V[[pos[g] for g in ii],k]=1
        X=spl.splu(Kff).solve(-(Kfc@V))
        Q=Kcc@V+Kcf@X   # charge on each conductor node
        C=np.zeros((nk,nk))
        for k,ii in enumerate(grp):
            C[k,:]=Q[[pos[g] for g in ii],:].sum(0)
        return C
