"""The pseudo-spectral N_k must equal the direct convolution sum_{k'} adv(psi_{k'}, om_{k-k'})."""
import numpy as np, sys
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid; from advect import adv, WA
from residual import nonlin, conj_harm
g = Grid(Rn=50.0, E=6, J=16, Nphi=4*16+2, a=WA); M=16; nm=2*M+1; K=2
rng = np.random.default_rng(0)
PSI = [ (rng.standard_normal((g.NR,nm))+1j*rng.standard_normal((g.NR,nm)))*np.exp(-np.arange(nm)/20)[None,:] for _ in range(K+1)]
OM  = [ (rng.standard_normal((g.NR,nm))+1j*rng.standard_normal((g.NR,nm)))*np.exp(-np.arange(nm)/20)[None,:] for _ in range(K+1)]
def get(F, k):
    return F[k] if k >= 0 else conj_harm(F[-k])
N_fft = nonlin(g, M, PSI, OM, K)
for k in range(K+1):
    direct = sum(adv(g, M, get(PSI,kp), get(OM,k-kp), g.dxi) for kp in range(-K, K+1) if abs(k-kp) <= K)
    err = np.abs(N_fft[k]-direct).max()/np.abs(direct).max()
    print(f'k={k}: pseudo-spectral vs direct convolution, rel err {err:.3e}')
