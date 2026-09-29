# 41: e1-Oseen velocity Green tensor G^O_k and its gradients, direction-resolved (FLOAT, INDICATIVE).
# Representation (exact):  G^O(z) = int_0^inf e^{-lam s} E(z - s e1, nu s) ds,  lam = i k Om,
#   E(z,tau) = g_tau I + Hess psi_tau  (Leray-projected heat kernel),  -Lap psi = g,
#   g = e^{-q}/(4 pi tau),  d_a psi = -x_a F(q)/(8 pi tau),  q = |x|^2/(4 tau),  F(q) = (1-e^{-q})/q.
# F^{(m)}(q) = (-1)^m gamma(m+1,q)/q^{m+1}  (stable; series for small q).
# Symbol check: int e^{-s(lam + i xi1 + nu|xi|^2)} ds = 1/(lam + i xi1 + nu |xi|^2), times (I - xi xi^T/|xi|^2).
# drift=0 reproduces the drift-free G^S = calG I - lam^-1 Hess h (checked in __main__).
# Output: nu_j(r,theta) = |k| * ||grad^j G||_Frobenius, j = 0,1,2, on a polar grid, theta in [0,pi]
# (z2 -> -z2 symmetry), saved to npz.
import numpy as np, sympy as sp, sys, time
from scipy.special import gammainc, factorial
nu = 2/65
import os
OUT = os.environ.get('COLLAR_OUT', '.')

# ---- symbolic tensors (F as an undefined function of q) ----
x, y, tau = sp.symbols('x y tau', real=True)
q = (x**2 + y**2)/(4*tau)
Ff = sp.Function('F')
X = [x, y]
psi1 = [-X[a]*Ff(q)/(8*sp.pi*tau) for a in range(2)]
gexp = sp.exp(-q)/(4*sp.pi*tau)
Fs = sp.symbols('F0:5')
def dF(e, v):
    return sp.diff(e, v)
def to_num(e):
    # replace derivative objects of F(q) by symbols
    e = e.doit()
    reps = {}
    for d in e.atoms(sp.Derivative):
        m = d.derivative_count
        reps[d] = Fs[m]
    for s_ in e.atoms(sp.Subs):
        m = s_.expr.derivative_count
        reps[s_] = Fs[m]
    e = e.xreplace(reps).xreplace({Ff(q): Fs[0]})
    return sp.lambdify((x, y, tau) + tuple(Fs), e, 'numpy')
# tensors: T0[a][b], T1[a][b][c], T2[a][b][c][d]
def build():
    I = lambda a, b: 1 if a == b else 0
    keys, exprs = [], []
    for a in range(2):
        for b in range(2):
            e0 = I(a, b)*gexp + sp.diff(psi1[a], X[b])
            keys.append((0, (a, b))); exprs.append(e0)
            for c in range(2):
                e1 = sp.diff(e0, X[c]); keys.append((1, (a, b, c))); exprs.append(e1)
                for d in range(2):
                    keys.append((2, (a, b, c, d))); exprs.append(sp.diff(e1, X[d]))
    reps = {}
    exprs = [e.doit() for e in exprs]
    for e in exprs:
        for d in e.atoms(sp.Derivative): reps[d] = Fs[d.derivative_count]
        for s_ in e.atoms(sp.Subs): reps[s_] = Fs[s_.expr.derivative_count]
    exprs = [e.xreplace(reps).xreplace({Ff(q): Fs[0]}) for e in exprs]
    f = sp.lambdify((x, y, tau) + tuple(Fs), exprs, 'numpy', cse=True)
    return keys, f
def Fderivs(qv):
    out = []
    qv = np.maximum(qv, 1e-300)
    small = qv < 1e-3
    for m in range(5):
        big = (-1)**m*gammainc(m+1, qv)*factorial(m)/qv**(m+1)
        ser = sum((-qv)**n/(factorial(n)*(n+m+1)) for n in range(8))*(-1)**m
        out.append(np.where(small, ser, big))
    return out

def sgrid(k, h=None, smax=float(os.environ.get('SMAX', 80)), nlog=900):
    h = h or min(0.02, 0.6/(k*0.52)/2)       # >= ~12 pts per oscillation period at Om<=0.52
    s1 = np.geomspace(1e-16, 0.05, nlog)
    n2 = int(np.ceil((smax-0.05)/h)); n2 += n2 % 2
    s2 = np.linspace(0.05, smax, n2+1)
    # weights: trapezoid in u=ln s on log part (smooth in u), Simpson on uniform part
    u = np.log(s1); du = u[1]-u[0]
    w1 = np.full(nlog, du); w1[0] = w1[-1] = du/2; w1 *= s1
    w2 = np.ones(n2+1); w2[1:-1:2] = 4; w2[2:-1:2] = 2; w2 *= (s2[1]-s2[0])/3
    w2[0] += w1[-1]   # s=0.05 shared: merge the log-part endpoint weight
    return np.concatenate([s1[:-1], s2]), np.concatenate([w1[:-1], w2])

def kernel_tensors(T, zx, zy, k, Om, drift, S, Wt):
    """zx,zy: arrays (P,) ; returns list of complex tensors dicts evaluated, shape (P,)"""
    lam = 1j*k*Om
    ph = np.exp(-lam*S)*Wt                       # (Ns,)
    out = {j: {} for j in range(3)}
    xs = zx[:, None] - drift*S[None, :]; ys = zy[:, None] + 0*S[None, :]
    ta = nu*S[None, :] + 0*xs
    qv = (xs**2+ys**2)/(4*ta)
    Fd = Fderivs(qv)
    keys, f = T
    vals = f(xs, ys, ta, *Fd)
    for (j, key), val in zip(keys, vals):
        out[j][key] = (val*ph[None, :]).sum(1)
    # tail s > S_end by integration by parts: int_S^inf e^{-lam s} f = e^{-lam S} sum_m f^(m)(S)/lam^(m+1)
    # (f^(m) by central differences, step hd; 4 terms). Without it the far grid is truncation-dominated.
    Se = S[-1]; hd = 0.05; sp_ = Se + hd*np.arange(-3, 4)
    xs = zx[:, None] - drift*sp_[None, :]; ys = zy[:, None] + 0*sp_[None, :]; ta = nu*sp_[None, :] + 0*xs
    vals = f(xs, ys, ta, *Fderivs((xs**2+ys**2)/(4*ta)))
    c = [np.array([0, 0, 0, 1, 0, 0, 0.]), np.array([-1, 9, -45, 0, 45, -9, 1])/(60*hd),
         np.array([2, -27, 270, -490, 270, -27, 2])/(180*hd**2), np.array([1, -8, 13, 0, -13, 8, -1])/(8*hd**3)]
    for (j, key), val in zip(keys, vals):
        val = np.broadcast_to(val, xs.shape)
        out[j][key] = out[j][key] + np.exp(-lam*Se)*sum((val*cm[None, :]).sum(1)/lam**(m+1) for m, cm in enumerate(c))
    return out

def frob(Tj):
    return np.sqrt(sum(np.abs(v)**2 for v in Tj.values()))

def closed_S(k, Om, r):
    """drift-free closed form Frobenius norms |k| ||grad^j G^S||, j=0,1,2 at (r,0)."""
    from mpmath import besselk, mpf, mpc, sqrt, pi, log, diff
    lam = 1j*k*Om; kap = np.sqrt(lam/nu)
    out = []
    import mpmath as mp
    kapm = mp.mpc(kap.real, kap.imag)
    calG = lambda X, Y: mp.besselk(0, kapm*mp.sqrt(X*X+Y*Y))/(2*mp.pi*nu)
    h = lambda X, Y: (mp.besselk(0, kapm*mp.sqrt(X*X+Y*Y)) + mp.log(mp.sqrt(X*X+Y*Y)))/(2*mp.pi)
    lamm = mp.mpc(0, k*Om)
    def G(a, b, X, Y, dx, dy):
        o = [0, 0]; o[a] += 1; o[b] += 1
        v = -mp.diff(h, (X, Y), (o[0]+dx, o[1]+dy))/lamm
        if a == b: v += mp.diff(calG, (X, Y), (dx, dy))
        return v
    for j in range(3):
        tot = 0
        import itertools
        for a in range(2):
            for b in range(2):
                for ds in itertools.product(range(2), repeat=j):
                    dx = ds.count(0); dy = ds.count(1)
                    tot += abs(G(a, b, mp.mpf(r), mp.mpf(0), dx, dy))**2
        out.append(k*float(mp.sqrt(tot)))
    return out

if __name__ == "__main__":
    t0 = time.time()
    k = float(sys.argv[1]); Om = float(sys.argv[2]); drift = float(sys.argv[3])
    nr = int(sys.argv[4]) if len(sys.argv) > 4 else 120
    nth = int(sys.argv[5]) if len(sys.argv) > 5 else 73
    hfac = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
    T = build(); print("sympy built %.1fs" % (time.time()-t0), flush=True)
    S, Wt = sgrid(k, h=min(0.02, 0.6/(k*0.52)/2)*hfac, nlog=int(900*max(1, 1/hfac)))
    rg = np.geomspace(1e-5, 60, nr); th = np.linspace(0, np.pi, nth)
    NU = np.zeros((3, nr, nth))
    for i, r in enumerate(rg):
        o = kernel_tensors(T, r*np.cos(th), r*np.sin(th), k, Om, drift, S, Wt)
        for j in range(3): NU[j, i] = k*frob(o[j])
    np.savez(OUT+f"/nuO_k{int(k)}_Om{Om}_d{drift}_n{nr}x{nth}_h{hfac}.npz", rg=rg, th=th, NU=NU)
    print("grid done %.1fs  Ns=%d" % (time.time()-t0, len(S)), flush=True)
    if drift == 0:
        for r in [1e-2, 1.0, 3.0, 10.0]:
            i = np.argmin(abs(rg-r)); cs = closed_S(k, Om, rg[i])
            print("r=%.3g  quad %s  closed %s" % (rg[i], ["%.6g" % v for v in NU[:, i, 0]], ["%.6g" % v for v in cs]))
    print("time %.1f" % (time.time()-t0))
