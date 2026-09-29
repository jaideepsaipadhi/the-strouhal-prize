"""px_core.py -- float (INDICATIVE) estimates for the parametrix gluing error E
(106_PARAMETRIX_NUMBERS.md).  Model: whole-plane Oseen about e1 at lambda = i k Om,
periodic FFT box, per-harmonic L2 (Leray H) norm.  NOT interval arithmetic.

Parametrix  P f = chi1 Lcore^{-1} eta1 f + chi2 Lext^{-1} eta2 f  on the overlap [R1,R2]
split in three consecutive ramps:  chi2: 0->1 on [R1,a],  eta2: 0->1 on [a,b],
chi1: 1->0 on [b,R2]  (so chi2*eta2 = eta2, chi1*eta1 = eta1).
Profiles: 'lin' (ramps equal in r) or 'log' (ramps equal in log r), C^1 cosine ramps.

E_a f = P[ [L,chi2] u + p grad chi2 ],  (u,p) = Oseen(eta2 P f)
E_b f = P[ [L,chi1] u + p grad chi1 ],  (u,p) = Oseen(eta1 P f)   (proxy for Lcore^{-1}; no cylinder)
E_c f = chi2 P[ (Ub-e1).grad u + u.grad Ub ], (u,p) = Oseen(eta2 P f), Ub = steady Oseen wake of drag Fd
[L,chi]u = (d1 chi) u - 2 nu (grad chi . grad) u - nu (Lap chi) u.
Norms by power iteration on E*E with exact adjoints (all multipliers / pointwise ops).
"""
import numpy as np, scipy.fft as sfft

NU = 2/65; OM = 0.436271; FD = 1.36

def ramp(t):
    t = np.clip(t, 0, 1); return 0.5 - 0.5*np.cos(np.pi*t)

def cut_profile(r, lo, hi, mode, up=True):
    if mode == 'lin': t = (r - lo)/(hi - lo)
    else: t = np.log(np.maximum(r, 1e-9)/lo)/np.log(hi/lo)
    c = ramp(t); return c if up else 1 - c

def split(R1, R2, mode):
    if mode == 'lin':
        a = R1 + (R2-R1)/3; b = R1 + 2*(R2-R1)/3
    else:
        q = (R2/R1)**(1/3); a = R1*q; b = R1*q*q
    return a, b

class Grid:
    def __init__(self, L, N):
        self.L, self.N = L, N; self.h = 2*L/N
        x = -L + self.h*np.arange(N); self.X1, self.X2 = np.meshgrid(x, x, indexing='ij')
        self.r = np.hypot(self.X1, self.X2)
        xi = 2*np.pi*sfft.fftfreq(N, d=self.h); self.K1, self.K2 = np.meshgrid(xi, xi, indexing='ij')
        self.K2s = self.K1**2 + self.K2**2; self.K2s0 = self.K2s.copy(); self.K2s0[0, 0] = 1.0
    def grad(self, f):
        F = sfft.fft2(f); return np.real(sfft.ifft2(1j*self.K1*F)), np.real(sfft.ifft2(1j*self.K2*F))
    def lap(self, f):
        return np.real(sfft.ifft2(-self.K2s*sfft.fft2(f)))

def leray(g, F1, F2):
    d = (g.K1*F1 + g.K2*F2)/g.K2s0
    return F1 - g.K1*d, F2 - g.K2*d

def P_real(g, v1, v2):
    F1, F2 = leray(g, sfft.fft2(v1), sfft.fft2(v2)); return sfft.ifft2(F1), sfft.ifft2(F2)

def oseen_V(g, k, s1, s2):
    """source s (complex fields) -> V = (u1,u2,d1u1,d1u2,d2u1,d2u2,p)."""
    F1, F2 = sfft.fft2(s1), sfft.fft2(s2)
    D = 1j*k*OM + 1j*g.K1 + NU*g.K2s
    if k == 0: D = D.copy(); D[0, 0] = 1.0   # box regularisation (mean mode killed)
    P1, P2 = leray(g, F1, F2); U1, U2 = P1/D, P2/D
    if k == 0: U1[0, 0] = U2[0, 0] = 0
    Pp = -1j*(g.K1*F1 + g.K2*F2)/g.K2s0
    outs = [U1, U2, 1j*g.K1*U1, 1j*g.K1*U2, 1j*g.K2*U1, 1j*g.K2*U2, Pp]
    return [sfft.ifft2(o) for o in outs]

def oseen_V_adj(g, k, W):
    Wh = [sfft.fft2(w) for w in W]
    D = 1j*k*OM + 1j*g.K1 + NU*g.K2s
    if k == 0: D = D.copy(); D[0, 0] = 1.0
    Dc = np.conj(D)
    # adjoint of U = P F / D, dU = i K U : collect conj multipliers
    A1 = (Wh[0] + np.conj(1j*g.K1)*Wh[2] + np.conj(1j*g.K2)*Wh[4])/Dc
    A2 = (Wh[1] + np.conj(1j*g.K1)*Wh[3] + np.conj(1j*g.K2)*Wh[5])/Dc
    if k == 0: A1[0, 0] = A2[0, 0] = 0
    A1, A2 = leray(g, A1, A2)
    Pp = np.conj(-1j/g.K2s0)*Wh[6]
    A1 = A1 + g.K1*Pp; A2 = A2 + g.K2*Pp
    return sfft.ifft2(A1), sfft.ifft2(A2)

def build_ops(g, k, mode_op, R1, R2, prof, Ub=None):
    a, b = split(R1, R2, prof); r = g.r
    chi2 = cut_profile(r, R1, a, prof, up=True)
    eta2 = cut_profile(r, a, b, prof, up=True); eta1 = 1 - eta2
    chi1 = cut_profile(r, b, R2, prof, up=False)
    body = (r >= 1.0).astype(float)
    if mode_op == 'a':  chi, eta = chi2, eta2
    elif mode_op == 'b': chi, eta = chi1, eta1*body
    if mode_op == 'pa': chi, eta = chi2, eta2
    if mode_op == 'pb': chi, eta = chi1, eta1*body
    if mode_op in ('a', 'b', 'pa', 'pb'):
        c1, c2 = g.grad(chi); lc = g.lap(chi)
        M = np.zeros((2, 7) + r.shape)
        if mode_op in ('a', 'b'):
            for i in range(2):
                M[i, i] += c1 - NU*lc
                M[i, 2+i] += -2*NU*c1; M[i, 4+i] += -2*NU*c2
        M[0, 6] += c1; M[1, 6] += c2
    elif mode_op == 'c':
        eta = eta2; w1, w2, g11, g12, g21, g22 = Ub   # Ub-e1 = (w1,w2), gij = d_i w_j
        M = np.zeros((2, 7) + r.shape)
        # (w.grad) u_i = w1 d1u_i + w2 d2u_i ; (u.grad) w_i = u1 d1 w_i + u2 d2 w_i
        for i in range(2):
            M[i, 2+i] += chi2*w1; M[i, 4+i] += chi2*w2
        M[0, 0] += chi2*g11; M[0, 1] += chi2*g21
        M[1, 0] += chi2*g12; M[1, 1] += chi2*g22
    def fwd(f1, f2):
        p1, p2 = P_real(g, f1, f2)
        V = oseen_V(g, k, eta*p1, eta*p2)
        o1 = sum(M[0, j]*V[j] for j in range(7)); o2 = sum(M[1, j]*V[j] for j in range(7))
        return P_real(g, o1, o2)
    def adj(h1, h2):
        q1, q2 = P_real(g, h1, h2)
        W = [M[0, j]*q1 + M[1, j]*q2 for j in range(7)]
        a1, a2 = oseen_V_adj(g, k, W)
        return P_real(g, eta*a1, eta*a2)
    return fwd, adj

def opnorm(g, fwd, adj, iters=20, seed=0):
    rng = np.random.default_rng(seed)
    f1 = rng.standard_normal(g.r.shape) + 0j; f2 = rng.standard_normal(g.r.shape) + 0j
    s = 0.0; hist = []
    for _ in range(iters):
        n = np.sqrt(np.sum(abs(f1)**2 + abs(f2)**2)); f1, f2 = f1/n, f2/n
        e1, e2 = fwd(f1, f2); s = np.sqrt(np.sum(abs(e1)**2 + abs(e2)**2)); hist.append(s)
        f1, f2 = adj(e1, e2)
    return s, hist

def wake(g, F=FD):
    """steady Oseen far wake minus e1: Gaussian deficit + potential source; smoothed x1<=1."""
    x, y = g.X1, g.X2; xp = np.maximum(x, 1.0)
    w1 = -F/np.sqrt(4*np.pi*NU*xp)*np.exp(-y**2/(4*NU*xp))*(x > 0)
    r2 = np.maximum(g.r**2, 1.0)
    w1 = w1 + F/(2*np.pi)*x/r2; w2 = F/(2*np.pi)*y/r2
    w1 = w1*(g.r >= 1); w2 = w2*(g.r >= 1)
    g11, g21 = g.grad(w1); g12, g22 = g.grad(w2)   # g_ij = d_i w_j
    return w1, w2, g11, g12, g21, g22

def symbol_norms(k, n=4001, X=None):
    """r_k = sup 1/|D|, g_k = sup |xi|/|D| for whole-plane Oseen, k != 0."""
    lam = k*OM; X = X or max(40.0, 6*np.sqrt(lam/NU) + 3*lam)
    s = np.linspace(-X, X, n); A, B = np.meshgrid(s, np.linspace(0, X, n//2), indexing='ij')
    D = np.hypot(lam + A, NU*(A**2 + B**2)); q = np.sqrt(A**2 + B**2)
    return float(np.max(1/D)), float(np.max(q/D))

def cut_sups(g, R1, R2, prof, which):
    a, b = split(R1, R2, prof)
    chi = cut_profile(g.r, R1, a, prof, True) if which == 'a' else cut_profile(g.r, b, R2, prof, False)
    c1, c2 = g.grad(chi); lc = g.lap(chi)
    return float(np.max(abs(c1 - NU*lc))), float(np.max(np.hypot(c1, c2)))
