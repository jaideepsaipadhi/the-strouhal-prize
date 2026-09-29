import numpy as np, scipy.sparse.linalg as spla, sys, time
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid; from d0full import assemble_D0, WA
g=Grid(Rn=50.,E=6,J=14,Nphi=4*12+2,a=WA); M=12; nm=2*M+1; NR=g.NR
rng=np.random.default_rng(7)
def band(s,W=6):
    C=np.zeros((NR,nm),dtype=complex)
    for j,m in enumerate(range(-M,M+1)):
        if abs(m)<=W: C[:,j]=(rng.standard_normal(NR)+1j*rng.standard_normal(NR))*s*np.exp(-abs(m)/3)
    return (C+np.conj(C[:,::-1]))/2
PSIb,OMb = band(0.02), band(0.02)
for k in (0,1,3):
    t0=time.time(); D=assemble_D0(g,M,PSIb,OMb,k,0.45,2/60.,W=10)
    lu=spla.splu(D); b=rng.standard_normal(D.shape[0])+1j*rng.standard_normal(D.shape[0])
    x=lu.solve(b); res=np.abs(D@x-b).max()/np.abs(b).max()
    print(f'k={k}: dim {D.shape[0]}, nnz {D.nnz}, LU {time.time()-t0:.1f}s, solve residual {res:.2e}')
