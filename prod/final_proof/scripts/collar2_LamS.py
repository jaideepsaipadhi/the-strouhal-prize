#!/usr/bin/env python3
"""87 -- single-layer constant Lambda_S(k) = sup_{|x|>=100} W(x) || |E_k|_F (x - .) ||_{L2(|y| = 100)}  (FLOAT, IND).
Line (tangent) approximation of the r = 100 circle (kernel scale <= 0.03 << 100 at k >= 290): for x = y0 + d n (y0 on the
circle, n outward), || E_k(d n + t tau) ||_{L2(dt)}^2 = (1/2pi) int |g(eta_t)|_F^2 d eta_t,
g_ij(eta_t) = (1/2pi) int P^_ij(xi) e^{i eta_n d} / (i k Om + i xi_1 + nu |xi|^2) d eta_n  (Fourier restriction to a line).
TRUE Leray-projected tensor (|P^|_F = 1), TRUE W(x) at each point, sup over theta and d.  Replaces 78's flat estimate
(W_max * sqrt2 * scalar K0 with the downstream wake factor e^{s/nu}), which pairs the upstream weight with the downstream wake.
Validation: the scalar (P^ -> 1) Fourier line norm vs direct quadrature of e^{a t cos phi} K0(q|t|)/(2 pi nu).
Run: python3 scripts/collar2_LamS.py > scripts/collar2_LamS.log   (~1 min)"""
import math, json, sys, numpy as np
from scipy import special, integrate
nu, Om = 2/65, 0.42; a = 1/(2*nu)
def W(x1, x2):
    r = math.hypot(x1, x2); return math.sqrt((1+r)*(1+r-x1))
N1, N2 = 3001, 6001
def line_norm(k, phi, d=0.0, scalar=False, c=None):
    c = c or max(5.0, math.sqrt(max(k, 1)*Om/nu))
    u = (np.arange(N2) + 0.5)/N2*math.pi - math.pi/2; en = c*np.tan(u); wn = c/np.cos(u)**2*math.pi/N2
    v = (np.arange(N1) + 0.5)/N1*math.pi - math.pi/2; et = c*np.tan(v); wt = c/np.cos(v)**2*math.pi/N1
    cp, sp = math.cos(phi), math.sin(phi)
    tot = 0.0
    for i0 in range(0, N1, 250):
        T = et[i0:i0+250, None]; Nn = en[None, :]
        x1 = T*cp - Nn*sp; x2 = T*sp + Nn*cp; r2 = x1**2 + x2**2 + 1e-300
        den = 1j*(k*Om + x1) + nu*r2
        ph = np.exp(1j*Nn*d)*wn[None, :]/(2*math.pi)
        if scalar:
            g = ((1/den)*ph).sum(1); F2 = abs(g)**2
        else:
            g11 = ((x2**2/r2/den)*ph).sum(1); g12 = ((-x1*x2/r2/den)*ph).sum(1); g22 = ((x1**2/r2/den)*ph).sum(1)
            F2 = abs(g11)**2 + 2*abs(g12)**2 + abs(g22)**2
        tot += (F2*wt[i0:i0+250]).sum()
    return math.sqrt(tot/(2*math.pi))
def scalar_direct(k, phi):
    q = np.sqrt(a**2 + 1j*k*Om/nu)
    f = lambda t: abs(math.exp(a*t*math.cos(phi))*special.kv(0, q*abs(t))/(2*math.pi*nu))**2
    s = 0.0
    for lo, hi in [(-5, -1e-3), (-1e-3, 0), (0, 1e-3), (1e-3, 5)]:
        s += integrate.quad(f, lo, hi, limit=400)[0]
    return math.sqrt(s)
def flat78(k):   # 78's estimate, for reference
    mu = np.sqrt(1/(4*nu**2) + 1j*k*Om/nu)
    f = lambda s: abs(special.kv(0, mu*s))**2*np.exp(s/nu)
    v1, _ = integrate.quad(f, 0, 1e-3, limit=200); v2, _ = integrate.quad(f, 1e-3, 5, limit=400)
    return W(-101, 0)*math.sqrt(2*(v1+v2))*math.sqrt(2)/(2*math.pi*nu)
if __name__ == '__main__':
    out = {}
    print("collar2_LamS: single-layer constant Lambda_S(k) (true W, true Leray tensor, line approx). FLOAT, IND.")
    for k in (290,):
        for phi in (0.0, math.pi/2, math.pi/4):
            print(f"  validation k={k} phi={phi:.3f}: scalar Fourier {line_norm(k, phi, scalar=True):.5f}  direct quad {scalar_direct(k, phi):.5f}")
    th_star = None
    for k in (290, 600, 2000):
        best = (0, None); rows = []
        ths = np.linspace(0, math.pi, 10) if th_star is None else [th_star, math.pi]
        ds = (0.0, 0.01) if th_star is None else (0.0,)
        for th in ths:
            for d in ds:
                x1, x2 = (100+d)*math.cos(th), (100+d)*math.sin(th)
                N = line_norm(k, th + math.pi/2, d)          # tangent direction
                val = W(x1, x2)*N
                rows.append((th, d, N, val))
                if val > best[0]: best = (val, (th, d, N))
        if th_star is None:
            th0 = best[1][0]
            for th in np.linspace(th0 - 0.17, th0 + 0.17, 5):
                x1, x2 = 100*math.cos(th), 100*math.sin(th)
                N = line_norm(k, th + math.pi/2, 0.0); val = W(x1, x2)*N
                if val > best[0]: best = (val, (th, 0.0, N))
            th_star = best[1][0]
        fl = flat78(k)
        print(f"  k={k:5d}: Lambda_S = {best[0]:8.2f} at theta={best[1][0]:.3f} d={best[1][1]} (|E|_F line norm {best[1][2]:.4f});"
              f"  78 flat estimate {fl:.1f}  (ratio {fl/best[0]:.2f})" + ("" if k == 290 else "  [k > 290: theta in {argmax(290), pi} only]"), flush=True)
        out[k] = dict(LamS=best[0], theta=best[1][0], d=best[1][1], N=best[1][2], flat78=fl)
    json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1)
