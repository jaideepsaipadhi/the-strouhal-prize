"""249: rigorous per-mode L2 -> Y_c bound for Pi_1 on data z supported in [rho0, rho_b] = [20, 34.7] (the K-split leakage z_K).
Reduction (249 §1): ||Pi_1 z||_{Y_c,m} <= ||chi1 psi_m||_{L2(D2)},  ||z||_{L2} >= ||P z|| = ||grad psi||, psi harmonic on [1,20] and r > rho_b.
  c_m^2 <= sup N/E,  N = int_20^rb chi1^2 psi^2 r dr + I_m psi(20)^2,
                     E = int_20^rb (r psi'^2 + m^2 psi^2/r) dr + a_m psi(20)^2 + m psi(rb)^2   (m >= 1; a_m = m coth(m ln 20))
  m = 0: psi(20) = 0, no psi(rb) term.
Certificate (ground-state / Barta substitution psi = u f, u > 0, C^1 piecewise-cubic Hermite):
  E - mu N >= 0 if  F := -r u' - r^2 u'' + m^2 u - mu chi1^2 r^2 u >= 0 on [20, rb],
                   (m>=1) a u(20) - 20 u'(20) - mu I_m u(20) >= 0,   m u(rb) + rb u'(rb) >= 0.
  Then c_m <= mu^{-1/2}.  u is built in floats (ODE shooting), then checked in arb (python-flint) piece by piece.
Tail: c_m <= rb/m for every m >= 1 (249 §1.3).
usage: OMP_NUM_THREADS=1 python3 pi1zk249_arb.py CUT(3|5) [npieces=3000]"""
import sys, numpy as np
from scipy.integrate import solve_ivp, quad
from flint import arb, ctx
ctx.prec = 120
CUT = int(sys.argv[1]) if len(sys.argv) > 1 else 5; NP = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
ra_f, rb_f = 28.9, 34.7; Lf = np.log(rb_f/ra_f)
RA, RB = arb('28.9'), arb('34.7'); LA = (RB/RA).log()
def S_f(t): return 3*t**2-2*t**3 if CUT == 3 else 6*t**5-15*t**4+10*t**3
def chi1_f(r):
    t = np.clip(np.log(r/ra_f)/Lf, 0, 1); return 1-S_f(t)
def chi1_a(r):   # r: arb ball within [20, rb]; returns ball enclosing chi1 on it (t clipped to [0,1] via monotone S)
    t = (r/RA).log()/LA
    lo, hi = t.lower(), t.upper()
    def S(x):
        x = max(min(x, arb(1)), arb(0)) if False else x
        return 3*x**2-2*x**3 if CUT == 3 else 6*x**5-15*x**4+10*x**3
    lo = arb(0) if lo < 0 else (arb(1) if lo > 1 else lo); hi = arb(0) if hi < 0 else (arb(1) if hi > 1 else hi)
    Slo, Shi = S(lo), S(hi)          # S monotone on [0,1]
    return 1 - arb.union(Slo, Shi) if False else 1 - (Slo.union(Shi))
def I_f(m):
    den = 20.**m-20.**-m; return quad(lambda r: ((r**m-r**-m)/den)**2*r, 1, 20, epsabs=0, epsrel=1e-13)[0]
def I_arb_upper(m):   # rigorous: closed form int_1^20 (r^m - r^-m)^2 r dr / den^2
    m_ = arb(m); d = arb(20)**m - arb(20)**(-m)
    if m == 1: J = (arb(20)**4-1)/4 - 2*(arb(20)**2-1)/2 + arb(20).log()
    else: J = (arb(20)**(2*m+2)-1)/(2*m+2) - 2*(arb(20)**2-1)/2 + (arb(20)**(2-2*m)-1)/(2-2*m)
    return J/d**2
def a_f(m): return m/np.tanh(m*np.log(20.))
def shoot(m, mu, dl):
    I = I_f(m) if m else 0.
    u0, du0 = (1.0, (a_f(m) - mu*I*(1+dl))/20.) if m else (1e-3, 1.0)
    rhs = lambda r, y: [y[1], (-y[1] + m*m*y[0]/r - mu*(chi1_f(r)**2+dl)*r*y[0])/r]
    return solve_ivp(rhs, (20., rb_f), [u0, du0], rtol=1e-13, atol=1e-15, dense_output=True)
def rbc(m, sol): u, du = sol.y[0, -1], sol.y[1, -1]; return m*u + rb_f*du, sol.y[0].min()
def certify(m, dl=0.02):
    # largest mu with right BC >= 0 and u > 0 (bisection), then back off 0.5 %
    lo, hi = 1e-6, 1.0
    for _ in range(60):
        mid = np.sqrt(lo*hi); b, umin = rbc(m, shoot(m, mid, dl))
        lo, hi = (mid, hi) if (b > 0 and umin > 0) else (lo, mid)
    mu = lo*0.995; sol = shoot(m, mu, dl)
    xs = np.linspace(20., rb_f, NP+1); Y = sol.sol(xs); U, DU = Y[0], Y[1]
    muA = arb(mu); ok = True; worst = None
    for i in range(NP):
        a, b = arb(xs[i]), arb(xs[i+1]); h = b - a
        ua, ub, da, db = arb(U[i]), arb(U[i+1]), arb(DU[i])*h, arb(DU[i+1])*h   # Hermite in s in [0,1]
        c0, c1 = ua, da; c2 = 3*(ub-ua) - 2*da - db; c3 = 2*(ua-ub) + da + db
        stack = [(arb(0), arb(1))]
        while stack:
            s0, s1 = stack.pop()
            s = (s0 + s1)/2 + arb(0, ((s1 - s0)/2).upper())
            r = a + h*s
            u = c0 + s*(c1 + s*(c2 + s*c3)); up = (c1 + s*(2*c2 + 3*s*c3))/h; upp = (2*c2 + 6*s*c3)/h**2
            F = -r*up - r*r*upp + m*m*u - muA*chi1_a(r)**2*r*r*u
            if F > 0 and u > 0:
                lb = F.lower(); worst = lb if worst is None or lb < worst else worst; continue
            if (s1 - s0) < arb(2)**-20: ok = False; print('FAIL at', r); stack = []; break
            stack += [(s0, (s0+s1)/2), ((s0+s1)/2, s1)]
        if not ok: break
    uL, duL, uR, duR = arb(U[0]), arb(DU[0]), arb(U[-1]), arb(DU[-1])
    bR = m*uR + RB*duR
    if m:
        am = arb(m)*((arb(20).log()*m*2).exp()+1)/((arb(20).log()*m*2).exp()-1)
        bL = am*uL - 20*duL - muA*I_arb_upper(m)*uL
    else: bL = arb(1)
    ok = ok and bR >= 0 and bL >= 0
    return ok, mu, (1/muA).sqrt(), worst, bL, bR
if __name__ == '__main__':
    print(f"CUT={CUT}, pieces={NP}")
    for m in (0, 1, 2, 3):
        ok, mu, c, w, bL, bR = certify(m)
        print(f"m={m}: certified={ok}  mu={mu:.8g}  c_m <= {c.str(8, radius=False)} (ball {c.str(6)})  min F lb {w.str(3, radius=False)}  bcL {bL.str(3, radius=False)} bcR {bR.str(3, radius=False)}", flush=True)
    print(f"tail m>=4: c_m <= rb/m <= {(RB/4).str(6)}")
