"""spec_: manufactured-solution validation of spec_core.Spec.resid (interior continuum operator incl. the
r-dependent wake map metric and dealiased advection), plus exact checks of the outer rows vs omann."""
import numpy as np, sympy as sy, time
import spec_core, omann

r, th, tau = sy.symbols('r theta tau', real=True)
Om_, Re_ = 0.36, 47.0
nu = 2.0/Re_
psi = r*sy.sin(th)*sy.exp(-r/40) + sy.Rational(3, 10)*sy.cos(2*th + tau)*sy.exp(-(sy.log(r) - 1)**2)
om = sy.cos(th)**3*sy.exp(-r/20)*(1 + sy.sin(tau)/2) + sy.sin(th)/(1 + r**2/50)*sy.cos(tau)
lap = lambda f: sy.diff(f, r, 2) + sy.diff(f, r)/r + sy.diff(f, th, 2)/r**2
Gs = r**2*(lap(psi) + om)
Fs = nu*lap(om) - (sy.diff(psi, th)*sy.diff(om, r) - sy.diff(psi, r)*sy.diff(om, th))/r - Om_*sy.diff(om, tau)
fp, fo, fG, fF = [sy.lambdify((r, th, tau), e, 'numpy') for e in (psi, om, Gs, Fs)]
# exact psi_xi|theta at xi (= r psi_r) for the boundary derivative
fpx = sy.lambdify((r, th, tau), r*sy.diff(psi, r), 'numpy')

print("MMS: interior residual error (max over interior nodes), relative to max|G|, max|F|")
for N, Np in [(16, 31), (24, 47), (32, 63), (40, 79), (48, 95)]:
    S = spec_core.Spec(N, Np, 2, 100.0)
    Rr = S.r[None, :, None]; T = S.theta[None]; ta = (2*np.pi*np.arange(S.NT)/S.NT)[:, None, None]
    P = fp(Rr, T, ta) + 0*ta*T; O = fo(Rr, T, ta) + 0*ta*T
    x = S.pack(P, O, 0.0, Om_, Re_)
    G, F = S.resid(x, parts=True)
    Ge = fG(Rr, T, ta) + 0*ta*T; Fe = fF(Rr, T, ta) + 0*ta*T
    eg = np.abs(G - Ge)[:, 1:-1].max()/np.abs(Ge).max(); ef = np.abs(F - Fe)[:, 1:-1].max()/np.abs(Fe).max()
    psx = S.Dxt(P); eb = np.abs(psx - (fpx(Rr, T, ta) + 0*ta*T)).max()/np.abs(psx).max()
    print("  N=%2d Np=%2d  |dG|=%.2e  |dF|=%.2e  |d psi_xi| (all nodes incl. wall/outer)=%.2e" % (N, Np, eg, ef, eb), flush=True)

# outer symbol vs omann (same formulas, independent object) at a harmonic lam_e
S = spec_core.Spec(24, 47, 2, 100.0)
an = omann.Ann(4, 47, 100.0, 2.0/Re_, 1j*2*Om_, a=S.aL)
q2, tsin, rs, cc = S.symbol(Re_, 1j*2*Om_)
print("outer symbol vs omann: |dq2|=%.1e |dtsin|=%.1e |drs|=%.1e |dcc|=%.1e" %
      (np.abs(q2-an.q2).max(), np.abs(tsin-an.tsin).max(), np.abs(rs-an.rs).max(), abs(cc-an.j2/(2*an.z))))
print("Lam vs omann: %.1e ; s_src vs omann: %.1e" % (np.abs(S.Lam - an.Lam).max(), np.abs(S.ssrc_exact(Re_)-an.s_src).max()))
# dealiasing: product of two band-limited fields is exact at nodes
A = np.cos(3*S.phi)[None, None, :]*np.cos(2*np.pi*np.arange(5)/5)[:, None, None]*np.ones((5, 25, 1))
B = np.sin(20*S.phi)[None, None, :]*np.ones((5, 25, 1))
print("dealias: |prod - pointwise| for band-limited product within band = %.1e" % np.abs(S.prod(A, A) - A*A).max())
