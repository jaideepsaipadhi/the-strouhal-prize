"""Does the deflation rank grow with domain size?  (L2''''' prediction: it should NOT.)
T = -D0^{-1} E with E = J - D0 (the harmonic coupling), applied MATRIX-FREE via the verified jvp and the factored
per-harmonic D0 blocks. Base state: a synthetic but consistent (psi_k, om_k) pair -- om_k chosen, psi_k solved from the
Poisson block -- so the k != 0 harmonics that generate E are present. The ABSOLUTE eigenvalues are not the physical
ones (that needs a converged orbit); what this measures is the DOMAIN DEPENDENCE of the count, which is the question.
Usage: python3 ranktest.py Rn E J M K
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, time
sys.path.insert(0,'/root/cyl/prod')
from grid import Grid; from block import poisson_block; from residual import jvp; from d0full import assemble_D0; from equil import ruiz, WA
Rn=float(sys.argv[1]); E=int(sys.argv[2]); J=int(sys.argv[3]); M=int(sys.argv[4]); K=int(sys.argv[5])
nu=2/60.; Om=0.45
g=Grid(Rn=Rn,E=E,J=J,Nphi=4*M+2,a=WA); nm=2*M+1; NR=g.NR; n=NR*nm
L,pde,G3=poisson_block(g,M)
def poisson(om):                                   # solve L psi = -G3 e^{2xi} om  (PDE rows), zero BC rows
    e2=np.exp(2*g.xi); b=np.zeros(n,dtype=complex)
    for i in range(NR):
        if pde[i]: b[i*nm:(i+1)*nm] = -(G3 @ (e2[i]*om[i]))
    return spla.spsolve(L.tocsc(), b).reshape(NR,nm)
rng=np.random.default_rng(11)
def wake(amp, mwidth):                             # synthetic wake-shaped vorticity, decaying outward
    ph=2*np.pi*np.arange(g.Nphi)/g.Nphi; th=ph-g.a*np.sin(ph)
    prof=np.exp(-(np.mod(th+np.pi,2*np.pi)-np.pi)**2/(2*mwidth**2))
    C=np.fft.fft(prof)/g.Nphi; cm=np.array([C[m%g.Nphi] for m in range(-M,M+1)])
    rad=amp*np.exp(-(g.xi-0.7)**2/0.5)
    return np.outer(rad, cm).astype(complex)
OMb=[wake(1.0,0.6), wake(0.35,0.5)][:K+1] + [wake(0.1,0.4) for _ in range(max(0,K-1))]
PSIb=[poisson(o) for o in OMb]
D0raw=[assemble_D0(g,M,PSIb[0],OMb[0],k,Om,nu,W=min(10,M)) for k in range(K+1)]
EQ=[ruiz(D) for D in D0raw]                       # (Ae, r, c): Ae = diag(r) A diag(c)
D0s=[e[0].tocsc() for e in EQ]; RS=[e[1] for e in EQ]; CS=[e[2] for e in EQ]
lus=[spla.splu(D) for D in D0s]
size=2*n
def Jv(v):
    dP=[];dO=[]
    for k in range(K+1):
        s=v[k*size:(k+1)*size]
        dP.append(s[:n].reshape(NR,nm)); dO.append(s[n:].reshape(NR,nm))
    out=jvp(g,M,PSIb,OMb,Om,dP,dO,0.0,K,nu)
    return np.concatenate([np.concatenate([a.ravel(),b.ravel()]) for a,b in out])
def D0v(v):
    return np.concatenate([D0raw[k] @ v[k*size:(k+1)*size] for k in range(K+1)])
def D0inv(v):
    out=[]
    for k in range(K+1):
        s_=v[k*size:(k+1)*size]
        out.append(CS[k]*lus[k].solve(RS[k]*s_))   # A^{-1} = C (R A C)^{-1} R
    return np.concatenate(out)
def T(v):
    v=np.ravel(v).astype(complex); return -D0inv(Jv(v)-D0v(v))
N=(K+1)*size
op=spla.LinearOperator((N,N),matvec=T,dtype=complex)
t0=time.time()
vals=spla.eigs(op,k=min(12,N-2),which='LM',tol=1e-6,return_eigenvectors=False)
a=np.sort(np.abs(vals))[::-1]
print(f'Rn={Rn:6.1f} E={E} J={J} M={M} K={K} dim={N}: |mu| = '+' '.join(f'{x:.3f}' for x in a[:8])
      +f'   #|mu|>=1: {int((a>=1).sum())}   [{time.time()-t0:.0f}s]', flush=True)
