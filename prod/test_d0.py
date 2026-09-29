"""D0's advection part must reproduce the matrix-free jvp restricted to the mean-flow (k'=k) coupling."""
import numpy as np, sys
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid; from d0block import d0_advection, WA
from advect import adv
g=Grid(Rn=50.,E=4,J=12,Nphi=4*10+2,a=WA); M=10; nm=2*M+1; NR=g.NR
rng=np.random.default_rng(5)
def band(s,W=6):
    C=np.zeros((NR,nm),dtype=complex)
    for j,m in enumerate(range(-M,M+1)):
        if abs(m)<=W: C[:,j]=(rng.standard_normal(NR)+1j*rng.standard_normal(NR))*s*np.exp(-abs(m)/3)
    C=(C+np.conj(C[:,::-1]))/2
    return C
PSIb, OMb = band(0.05), band(0.05)
dP, dO = band(1.0), band(1.0)
rows = d0_advection(g, M, PSIb, OMb, W=12)
out = np.zeros((NR,nm),dtype=complex)
for i,(rp,ro) in enumerate(rows):
    acc = np.zeros(nm,dtype=complex)
    for j,Mat in rp.items(): acc += Mat @ dP[j]
    for j,Mat in ro.items(): acc += Mat @ dO[j]
    out[i]=acc
ref = adv(g, M, PSIb, dO, g.dxi) + adv(g, M, dP, OMb, g.dxi)
print('D0 advection vs matrix-free adv: rel err', np.abs(out-ref).max()/np.abs(ref).max())
