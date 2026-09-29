"""spec2_: compare spec2_residual.evaluate vs spec_core.Spec.resid(parts=True) on identical random smooth inputs.
Inputs: random coefficients with geometric decay, Chebyshev deg <= N, phi-modes |m|<=M, t-harmonics |k|<=K/2
(so time products are exactly representable on spec's NT grid). Uses only the public Spec interface."""
import numpy as np, sys, spec2_residual as S2, spec_core as SC
def rnd(rng, K, Nx, M, dec):
    k = np.arange(-K, K+1)[:, None, None]; j = np.arange(Nx)[None, :, None]; m = np.arange(-M, M+1)[None, None, :]
    C = (rng.standard_normal((2*K+1, Nx, 2*M+1)) + 1j*rng.standard_normal((2*K+1, Nx, 2*M+1)))*dec**(abs(k)+j+abs(m))
    return 0.5*(C + np.conj(C[::-1, :, ::-1]))           # real field
def run(N, Np, K, psizero, seed=1, dec=0.6):
    sp = SC.Spec(N, Np, K); rng = np.random.default_rng(seed)
    Kin, M = K//2, Np//4
    Cp = 0*rnd(rng, Kin, N+1, M, dec) if psizero else rnd(rng, Kin, N+1, M, dec); Co = rnd(rng, Kin, N+1, M, dec)
    Om, Re = 0.8, 50.0; t = np.arange(sp.NT)*2*np.pi/sp.NT/Om
    s = 2*sp.xi/sp.L - 1
    def grid(C):  # values (NT, Nx, Np)
        return np.real(S2.evaluate(C, 0*C, Om, Re, sp.L, sp.xi, sp.phi, t)[0]*0 + _val(C, sp, t, Om))
    psi, om = _val(Cp, sp, t, Om), _val(Co, sp, t, Om)
    G, F = sp.resid(sp.pack(psi, om, 0.0, Om, Re), parts=True)
    Fp, Fo = S2.evaluate(Cp, Co, Om, Re, sp.L, sp.xi, sp.phi, t)
    Fp = np.transpose(Fp.real, (2, 0, 1)); Fo = np.transpose(Fo.real, (2, 0, 1))
    eG = np.abs(G-Fp); eF = np.abs(F-Fo)
    print("N=%d Np=%d K=%d psi%s: |G|=%.2e maxdiff G=%.2e ; |F|=%.2e maxdiff F=%.2e (at xi-idx %d)"
          % (N, Np, K, "=0" if psizero else "!=0", np.abs(Fp).max(), eG.max(), np.abs(Fo).max(), eF.max(),
             np.unravel_index(eF.argmax(), eF.shape)[1]), flush=True)
def _val(C, sp, t, Om):
    nk, Nx, nm = C.shape; K = (nk-1)//2; M = (nm-1)//2
    X0 = S2._cheb_mats(sp.xi, sp.L, Nx)[0]
    E = np.exp(1j*np.outer(sp.phi, np.arange(-M, M+1))); T = np.exp(1j*Om*np.outer(t, np.arange(-K, K+1)))
    return np.einsum('kjm,aj,bm,ck->cab', C, X0, E, T).real
for N, Np, K in [(24, 33, 4), (40, 65, 4), (56, 97, 6)]:
    run(N, Np, K, True); run(N, Np, K, False)
