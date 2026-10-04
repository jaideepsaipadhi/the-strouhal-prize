"""k0n_cancel.py -- 117 Lemma 117-T check: in a setting where the core solver C and the exterior solver X invert the SAME
operator (transparency condition (T)), the ring loop XY vanishes identically: E_{e->c} E_{c->e} y = 0.
Pseudo-spectral on a periodic box (constant-coefficient Oseen L = lam - nu Lap + d1, exact inverse by FFT; Leray pressure).
Also a MISMATCH run: C inverts L + delta (a wrong reaction term), X inverts L  => XY = O(delta).
Cut-offs: 112 smoothstep in log r; psi-gauge = ring mean in ds dtheta (112 Lemma 112-Psi); cuts written as
  C_chi u = grad^perp(chi (psi - c)) (core cut) and u - grad^perp((1-chi)(psi - c)) (exterior cut): both periodic-safe.
FLOAT check of an ALGEBRAIC identity (not a bound).  < 1 min.   usage: python3 k0n_cancel.py"""
import numpy as np
NU = 2/65; OM = 0.436271
import sys
N = int(sys.argv[1]) if len(sys.argv) > 1 else 512; Lb = 40.0
x = (np.arange(N) - N//2)*(2*Lb/N); X1, X2 = np.meshgrid(x, x, indexing='ij'); R = np.hypot(X1, X2) + 1e-300
k1 = 2*np.pi*np.fft.fftfreq(N, d=2*Lb/N); K1, K2 = np.meshgrid(k1, k1, indexing='ij'); KK = K1**2 + K2**2
F = np.fft.fft2; IF = np.fft.ifft2
def d1(f): return IF(1j*K1*F(f))
def d2(f): return IF(1j*K2*F(f))
def lap(f): return IF(-KK*F(f))

def solve(g, lam):
    """Oseen on the torus: lam u - nu Lap u + d1 u + grad p = g, div u = 0.  Returns u (2 comps), p."""
    g1, g2 = F(g[0]), F(g[1]); KKs = np.where(KK == 0, 1, KK)
    dv = (K1*g1 + K2*g2)/KKs; P1 = g1 - K1*dv; P2 = g2 - K2*dv; P1[0, 0] = g1[0, 0]; P2[0, 0] = g2[0, 0]
    sym = lam + NU*KK + 1j*K1
    ph = -1j*dv; ph[0, 0] = 0
    return np.array([IF(P1/sym), IF(P2/sym)]), IF(ph)

def Lop(u, lam): return np.array([lam*u[i] - NU*lap(u[i]) + d1(u[i]) for i in range(2)])
def grad(f): return np.array([d1(f), d2(f)])
def perp(f): return np.array([-d2(f), d1(f)])            # u = (-psi_y, psi_x)

def stream(u):
    """psi with u = perp(psi): periodic part from vorticity + linear part from the mean flow."""
    w = d1(u[1]) - d2(u[0]); KKs = np.where(KK == 0, 1, KK); ps = F(w)/(-KKs); ps[0, 0] = 0
    m1, m2 = u[0].mean(), u[1].mean()
    return IF(ps) + m2*X1 - m1*X2

SMOOTH = 'cinf'
def smooth(t):
    t = np.clip(t, 0, 1)
    if SMOOTH == 'poly': return 3*t*t - 2*t**3                      # 112's smoothstep (C^1: spectral Gibbs)
    a = np.where(t > 0, np.exp(-1/np.maximum(t, 1e-300)), 0.0); b = np.where(t < 1, np.exp(-1/np.maximum(1 - t, 1e-300)), 0.0)
    return a/(a + b)                                                # C^infinity transition
def cut_up(rin, rout):   # 0 for r<=rin, 1 for r>=rout (log smoothstep)
    return smooth(np.log(R/rin)/np.log(rout/rin))

def ringmean(f, rin, rout):
    m = (R >= rin) & (R <= rout); w = 1/R[m]**2
    return (f[m]*w).sum()/w.sum()

def comm(u, p, chi, rin, rout, lam, f, inner):
    """[L,chi]^psi u + p grad chi, computed as L(C_chi u) + grad(chi p) - chi (L u + grad p), with L u + grad p = f."""
    psi = stream(u); c = ringmean(psi, rin, rout); pc = p - ringmean(p, rin, rout)
    Cu = perp(chi*(psi - c)) if inner else u - perp((1 - chi)*(psi - c))   # always a compactly supported grad^perp (periodic-safe)
    return Lop(Cu, lam) + grad(chi*pc) - chi*f

def nrm(v): return float(np.sqrt(sum((abs(c)**2).sum() for c in v)*(2*Lb/N)**2))
def leray_nrm(v):
    g1, g2 = F(v[0]), F(v[1]); KKs = np.where(KK == 0, 1, KK); dv = (K1*g1 + K2*g2)/KKs
    return nrm(np.array([IF(g1 - K1*dv), IF(g2 - K2*dv)]))

def run(lam, delta, R1=2.0, R2=24.0):
    L = np.log(R2/R1); q = lambda f: R1*np.exp(f*L)
    r0, r0p, ra, rb, rcp, rc = R1, q(.2), q(.4), q(.6), q(.8), R2
    chi1 = 1 - cut_up(rcp, rc); chi2 = cut_up(r0, r0p)
    bump = np.exp(-((X1 - 1.0)**2 + (X2 - 0.7)**2)/0.5)*(R < rb*0.9)
    y = np.array([bump*(1 + 0.3*X2), 0.5*bump*X1]).astype(complex)       # net force != 0, supported in r < rho_b
    u1, p1 = solve(y, lam + delta)                                        # core solver C (delta = mismatch)
    f1 = y - delta*u1                                                     # L u1 + grad p1 = y - delta u1 (true operator L)
    Yy = comm(u1, p1, chi1, rcp, rc, lam, f1, True)                             # E_{c->e} y   (on S1; + delta-residual in core)
    Yy_ext = Yy                                                           # commutator only (the delta-residual is a core-diagonal Z1 term)
    u2, p2 = solve(Yy_ext, lam)                                           # exterior solver X
    XYy = comm(u2, p2, chi2, r0, r0p, lam, Yy_ext, False)                        # E_{e->c} E_{c->e} y
    supp = lambda v, lo, hi: nrm(v*((R >= lo) & (R <= hi)))
    return dict(y=nrm(y), Yy=nrm(Yy_ext), Yy_offS1=nrm(Yy_ext) - supp(Yy_ext, rcp*0.999, rc*1.001),
                XYy=nrm(XYy), XYy_leray=leray_nrm(XYy), u2_on_S2=supp(u2, r0, r0p))

if __name__ == '__main__':
    for kname, lam in (('k=0 (lam=1e-2 damping)', 1e-2), ('k=0 (lam=1e-3)', 1e-3), ('k=1', 1j*OM), ('k=4', 4j*OM)):
        for delta in (0.0, 1e-3, 1e-2):
            o = run(lam, delta)
            print(f"{kname:24s} delta={delta:6.0e} | ||y||={o['y']:.3e} ||Yy||={o['Yy']:.3e} (off S1 {o['Yy_offS1']:.1e}) "
                  f"| ||u2||_S2={o['u2_on_S2']:.2e} | ||XYy||={o['XYy']:.3e}  ||P XYy||={o['XYy_leray']:.3e}  ratio {o['XYy']/o['y']:.2e}", flush=True)
