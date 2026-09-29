"""spec_: spectral orbit driver (ROUTE_B_RESIDUAL rounds 3-5).  NOT RUN TONIGHT (standing rule) -- see MORNING_RUNS.md.
Stages:
  A  low-res steady spectral solve at Re0 (K=0), copied to all time nodes of the low-res K grid.
  B  Hopf-mode seed q = harmonic-1 block of the FD orbit (orbit_Re50_64x32_R100_K3.npy, AM=0.75 map),
     cubic-interpolated in (xi, theta) onto the spectral nodes (interpolation used ONLY for the mode shape).
     phiref = q_om/|q_om|^2 so that <phiref, om_hat_1> = eps exactly for x = steady + eps q e^{i tau} + c.c.
  C  eps-continuation (mode 'eps': unknowns D, Om, Re) with secant predictor until Re >= 50, then mode 'fixRe'.
  D  exact spectral prolongation to full res; Kantorovich first-correction check eta0 = |dx_1|; Newton to tol.
  E  report St = Om/pi, sup residual, coefficient-sum of residual, per-axis coefficient decay, A1(25).
Usage: python3 spec_orbit.py N0 Np0 K0 N1 Np1 K1 [Re0]
"""
import sys, time, numpy as np
from math import factorial
from scipy.interpolate import CubicSpline, RegularGridInterpolator
import spec_core

a_ = sys.argv[1:]
N0, Np0, K0, N1, Np1, K1 = map(int, a_[:6]); Re0 = float(a_[6]) if len(a_) > 6 else 47.0
t0 = time.time()
def log(*s): print("[%6.0fs]" % (time.time()-t0), *s, flush=True)

# ---- A: steady at Re0
S0 = spec_core.Spec(N0, Np0, 0, 100.0)
R = S0.r[None, :, None]; T = S0.theta[None]
xs = S0.pack((R - 1/R)*np.sin(T), 0*R*T, 0.0, 0.0, Re0)
xs, nr, _ = spec_core.newton(S0, xs, 'steady', Retarget=Re0, tol=1e-10, maxit=15)
log("steady Re=%g |R|=%.1e C_D=%.6f" % (Re0, nr, xs[-3]))
S = spec_core.Spec(N0, Np0, K0, 100.0)
p0, o0, D0, _, _ = S0.unpack(xs)
psiS = np.repeat(p0, S.NT, 0); omS = np.repeat(o0, S.NT, 0)

# ---- B: mode shape from FD orbit harmonic 1
Nr, Nt, n = 64, 32, 64*32
X = np.load("orbit_Re50_64x32_R100_K3.npy"); OmFD = X[-2].real
xiF = np.linspace(0, np.log(100.0), Nr); phF = 2*np.pi*np.arange(Nt)/Nt; thF = phF - 0.75*np.sin(phF)
def interp(block):
    B = block.reshape(Nr, Nt)
    thx = np.concatenate([thF, [2*np.pi]]); Bx = np.concatenate([B, B[:, :1]], 1)
    out = np.zeros((S.Nx, S.Np), complex)
    for part, fac in ((Bx.real, 1), (Bx.imag, 1j)):
        C = CubicSpline(thx, part, axis=1, bc_type='periodic')          # periodic cubic in theta
        th = np.mod(S.theta, 2*np.pi)
        for i in range(S.Nx):
            row = CubicSpline(xiF, C(th[i]), axis=0)(S.xi[i])           # cubic in xi (row i of th)
            out[i] += fac*np.diag(row) if row.ndim == 2 else fac*row
    return out
qp = interp(X[2*n:3*n]); qo = interp(X[3*n:4*n])
phiref = (qo/np.vdot(qo, qo).real).ravel()
tau = 2*np.pi*np.arange(S.NT)/S.NT
def seed(eps):
    e = np.exp(1j*tau)[:, None, None]
    return S.pack(psiS + 2*np.real(eps*qp[None]*e), omS + 2*np.real(eps*qo[None]*e), D0, OmFD, Re0)
epsFD = np.sqrt(np.vdot(qo, qo).real)   # FD orbit amplitude in this normalisation (eps at Re=50, estimate)
log("FD mode interpolated; eps(Re=50) approx %.4f" % epsFD)

# ---- C: eps-continuation
hist = []; eps = 0.02*epsFD; de = 0.05*epsFD
x = seed(eps)
while True:
    if len(hist) >= 2:
        (ea, xa), (eb, xb) = hist[-2:]; xp = xb + (xb - xa)*(eps - eb)/(eb - ea)
    else: xp = x
    xn, nr, h = spec_core.newton(S, xp, 'eps', eps=eps, phiref=phiref, tol=1e-10, maxit=8, verbose=False)
    if nr > 1e-8:
        if not hist: raise SystemExit("first continuation step failed |R|=%.1e" % nr)
        de *= 0.5; eps = hist[-1][0] + de; log("  halve de -> %.4g" % de)
        if de < 1e-4*epsFD: raise SystemExit("STALLED")
        continue
    hist.append((eps, xn)); log("  eps=%.5f Re=%.5f Om=%.7f St=%.6f its=%d" % (eps, xn[-1], xn[-2], xn[-2]/np.pi, len(h)-1))
    if xn[-1] >= 50.0: break
    de = min(de*1.5, 0.15*epsFD); eps += de
(ea, xa), (eb, xb) = hist[-2:]
e = ea + (50 - xa[-1])*(eb - ea)/(xb[-1] - xa[-1])
x = xa + (xb - xa)*(e - ea)/(eb - ea); x[-1] = 50.0
x, nr, _ = spec_core.newton(S, x, 'fixRe', phiref=phiref, Retarget=50.0, tol=1e-11, maxit=10)
log("LOW-RES orbit Re=50: Om=%.8f St=%.7f |R|=%.1e" % (x[-2], x[-2]/np.pi, nr))
np.save("spec_orbit_Re50_low.npy", x)

# ---- D: prolong, Kantorovich first correction, Newton
S1 = spec_core.Spec(N1, Np1, K1, 100.0)
s1 = np.cos(np.pi*np.arange(N1+1)/N1)
qo1 = sum(f*spec_core.fourier_resample(spec_core.cheb_eval(spec_core.cheb_coeffs(g, 0), s1, 0), Np1, 1)
          for f, g in ((1, qo.real), (1j, qo.imag)))   # cheb_coeffs is real-only: split
phiref1 = (qo1/np.vdot(qo1, qo1).real).ravel()
x1 = spec_core.prolong(S, x, S1)
R1 = S1.resid(x1, 'fixRe', phiref=phiref1, Retarget=50.0); log("prolonged |R|_inf = %.3e" % np.abs(R1).max())
x1b, nr1, h1, eta0 = spec_core.newton(S1, x1, 'fixRe', phiref=phiref1, Retarget=50.0, tol=1e-30, maxit=1,
                                      return_first=True)
log("KANTOROVICH first correction eta0=|dx1|_inf=%.3e ; h_est = Lip*|DF^-1|*eta0 = 10*50*eta0 = %.3e (need < 0.5; constants ESTIMATED)"
    % (eta0, 500*eta0))
x1, nr1, h1 = spec_core.newton(S1, x1b, 'fixRe', phiref=phiref1, Retarget=50.0, tol=1e-11, maxit=10)
np.save("spec_orbit_Re50.npy", x1)

# ---- E: report
p, o, D, Om, Re = S1.unpack(x1)
G, F = S1.resid(x1, parts=True)
def coeffs(f):   # (t Fourier, xi Chebyshev, phi Fourier) coefficient array
    c = np.fft.fft(np.fft.fft(f, axis=0), axis=2)/(S1.NT*S1.Np)
    return spec_core.cheb_coeffs(c.real, 1) + 1j*spec_core.cheb_coeffs(c.imag, 1)
Rv = S1.resid(x1, 'fixRe', phiref=phiref1, Retarget=50.0)
log("FULL-RES orbit: Re=%.6f Om=%.9f St=%.8f C_D=%.7f" % (Re, Om, Om/np.pi, D))
log("  residual sup (all collocation rows) = %.3e" % np.abs(Rv).max())
for nm, f in (("G(psi)", G), ("F(om)", F)):
    c = np.abs(coeffs(f[:, 1:-1]))
    log("  %s interior coefficient-sum = %.3e (sup %.3e)" % (nm, c.sum(), np.abs(f[:, 1:-1]).max()))
co = np.abs(coeffs(o)); M = co.max()
log("  om decay: t-harmonic maxima", " ".join("%.1e" % v for v in co.max((1, 2))[:K1+1] / M))
log("  om decay: last 4 Chebyshev", " ".join("%.1e" % v for v in co.max((0, 2))[-4:] / M))
ph = co.max((0, 1)); mm = (Np1-1)//2
log("  om decay: phi modes m=%d..%d" % (mm-3, mm), " ".join("%.1e" % v for v in ph[mm-3:mm+1] / M))
aM = S1.a.max()
A1 = 2*sum((aM/2)**k/factorial(k) for k in range(26, 60))
log("  A1(25) = Jacobi-Anger tail sum_{n>25} 2(a/2)^n/n! at a=%.4f : %.2e" % (aM, A1))
