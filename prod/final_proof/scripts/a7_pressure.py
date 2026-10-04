#!/usr/bin/env python3
"""A7 (doc 72) -- Stokes-pressure constants for ONE pairing <L x, A y>, A = -P Delta (Stokes operator)
on the annulus D = {1 < r < R}, R = 100.  Float/mpmath, NOT interval: COMPUTED (INDICATIVE where sups ASSUMED).
Run: python3 scripts/a7_pressure.py > scripts/a7_pressure.log     (~1 min)

Conventions (72 §1): u = grad^perp psi = (-psi_y, psi_x), omega = Delta psi, Delta u = grad^perp omega,
one angular mode psi = g(r) e^{i m theta}.  (Delta u)_r = -(i m / r) omega,  (Delta u)_theta = omega'.
Leray: Delta u = P Delta u + grad pi, pi harmonic, Neumann data pi'(r_b) = (Delta u)_r(r_b), r_b in {1, R}.
Norms: ||f||^2 = 2 pi sum_m int |f_m|^2 r dr.  All ratios below are 2pi-free.

[1] Neumann-to-energy form: ||grad pi_m||^2 as a Hermitian form in the vorticity traces (a, b) = (omega_m(1), omega_m(R)),
    all m != 0 (sympy, exact), and m = 0 (pi_0 = const: no pressure).
[2] Numerical check of Delta u = -A u + grad pi, <A u, grad pi> = 0, (A u).n = 0 on both circles, m = 0,1,2,5,
    with omega(R) = 0 and with omega(R) != 0.
[3] gamma_m^2 = sup ||grad pi_m||^2 / ||Delta u_m||^2 over D(A) with omega(R) = 0 (tail T, core J0, time tail E),
    m = 0 .. 300 incl. m = 1 (log-resonant Lagrange basis), tau_m = gamma_m / sqrt(1 - gamma_m^2).
[4] sigma_m := || Ubar |D^2 pi_m|_op || / ||grad pi_m||, Ubar(r) = min(G (r-1), C_U)   (pressure-transport, 72 Lemma P2)
[5] leak_m(r0) := ||grad pi_m||_{r > r0} / ||grad pi_m||  and the cutoff constants of the E -> interface bridge (72 §5).
"""
import mpmath as mp, numpy as np, sympy as sp, sys
R = 100
mp.mp.dps = 40

# ---------------------------------------------------------------- [1]
def neumann_form():
    r, m, Rs = sp.symbols('r m R', positive=True)
    a, b = sp.symbols('a b')                      # omega traces (complex in general; form is Hermitian)
    al, be = sp.symbols('alpha beta')
    g = al*r**m + be*r**(-m)
    gp = sp.diff(g, r)
    eqs = [sp.Eq(gp.subs(r, 1), -sp.I*m*a), sp.Eq(gp.subs(r, Rs), -sp.I*m*b/Rs)]
    sol = sp.solve(eqs, [al, be], dict=True)[0]
    return sol, (r, m, Rs, a, b, al, be)

def pi_coeffs(m, a, b, Rv=R):
    """alpha, beta of pi_m = alpha r^m + beta r^-m for traces a=omega(1), b=omega(R); mp."""
    m = mp.mpf(m); Rv = mp.mpf(Rv)
    # m(alpha - beta) = -i m a ;  m(alpha R^{m-1} - beta R^{-m-1}) = -i m b / R
    M = mp.matrix([[1, -1], [Rv**m, -Rv**(-m)]]); rhs = mp.matrix([-1j*a, -1j*b])
    c = mp.lu_solve(M, rhs); return c[0], c[1]

def grad_pi_sq(m, a, b, Rv=R):
    """||grad pi_m||^2 / 2pi = [r conj(pi) pi']_1^R  (Green; pi harmonic)."""
    al, be = pi_coeffs(m, a, b, Rv)
    pi = lambda r: al*r**m + be*r**(-m)
    dpi = lambda r: m*(al*r**(m-1) - be*r**(-m-1))
    return mp.re(Rv*mp.conj(pi(Rv))*dpi(Rv) - mp.conj(pi(1))*dpi(1))

# ---------------------------------------------------------------- [2]
def leray_check(m, bR_nonzero, deg=8, seed=0, Rv=R):
    mp.mp.dps = 20
    """random polynomial psi_m on [1,R] with psi=psi'=0 at 1 and at R (no-slip, u.n=0 both ends),
    optionally omega(R) != 0; returns residuals of the Leray identity."""
    rng = np.random.default_rng(seed + 7*m + (1 if bR_nonzero else 0))
    t = sp.symbols('t'); rr = sp.symbols('r', positive=True)
    # psi = (r-1)^2 (R-r)^2 * q(r) [+ nothing]: psi = psi' = 0 at both ends; omega(R) generic != 0
    q = sum(sp.Rational(int(rng.integers(-9, 10)), 7) * ((rr-1)/(Rv-1))**j for j in range(deg))
    psi = (rr-1)**2 * (rr-Rv)**2 * q / Rv**4
    if not bR_nonzero:     # force omega(R)=0 by multiplying another (R-r) factor: psi'' (R) = 0
        psi = psi * (rr-Rv) / Rv
    if m == 0:
        # m = 0: u = psi' e_theta; psi(R) need not vanish (flux dof) -- keep it anyway, irrelevant here
        pass
    mm = sp.Integer(m)
    om = sp.diff(psi, rr, 2) + sp.diff(psi, rr)/rr - mm**2*psi/rr**2
    a = complex(om.subs(rr, 1)); b = complex(om.subs(rr, Rv))
    f_om = sp.lambdify(rr, om, 'mpmath'); f_omp = sp.lambdify(rr, sp.diff(om, rr), 'mpmath')
    if m == 0:
        al = be = mp.mpf(0); pi = lambda r: 0; dpi = lambda r: 0
    else:
        al, be = pi_coeffs(m, a, b, Rv)
        pi = lambda r: al*r**m + be*r**(-m)
        dpi = lambda r: m*(al*r**(m-1) - be*r**(-m-1))
    Dr = lambda r: -1j*m*f_om(r)/r; Dt = lambda r: f_omp(r)          # Delta u
    Gr = dpi; Gt = lambda r: 1j*m*pi(r)/r if m else 0                 # grad pi
    Ar = lambda r: -Dr(r) + Gr(r); At = lambda r: -Dt(r) + Gt(r)     # A u
    pts = [1, 1.5, 2, 4, 10, 30, Rv]
    ip = lambda f, g: mp.quad(lambda r: (mp.conj(f(r))*g(r)).real*r, pts)
    nD = ip(Dr, Dr) + ip(Dt, Dt); nA = ip(Ar, Ar) + ip(At, At); nG = ip(Gr, Gr) + ip(Gt, Gt)
    orth = mp.quad(lambda r: (mp.conj(Ar(r))*Gr(r) + mp.conj(At(r))*Gt(r))*r, pts)
    Gform = grad_pi_sq(m, a, b, Rv) if m else 0
    return dict(m=m, bR=abs(b), relid=float(abs(nD - nA - nG)/nD), orth=float(abs(orth)/nD),
                An1=float(abs(Ar(1))/mp.sqrt(nD)), AnR=float(abs(Ar(Rv))/mp.sqrt(nD)),
                green=float(abs(nG - Gform)/max(nG, 1e-300)) if m else 0.0, gam2=float(nG/nD))

# ---------------------------------------------------------------- [3]
def Ipow(p, a=1, b=R):
    p = mp.mpf(p); a = mp.mpf(a); b = mp.mpf(b)
    return mp.log(b/a) if p == -1 else (b**(p+1) - a**(p+1))/(p+1)

def gamma2(m):
    """sup ||grad pi_m||^2/||Delta u_m||^2, omega(R)=0; Lagrange system (4x4).  m=0 -> 0 exactly."""
    if m == 0: return mp.mpf(0)
    mp.mp.dps = int(4.2*m) + 60
    e = mp.mpf(R)**(-2*m); P = m*(1+e)/(1-e)                      # ||grad pi||^2 for omega(1)=1 (72 (P1))
    if m >= 2:
        ps = [m, -m, m+2, 2-m]
        fs = None
    if m == 1:   # resonant: particular solution r log r replaces r^{2-m} = r^m
        r = mp.mpf
        basis = [lambda r: r, lambda r: 1/r, lambda r: r**3, lambda r: r*mp.log(r)]
        dbas = [lambda r: 1, lambda r: -1/r**2, lambda r: 3*r**2, lambda r: mp.log(r)+1]
        A = mp.matrix(4, 4); rhs = mp.matrix([1, 0, 0, 0])
        pts = [1, 2, 5, 20, R]
        for j in range(4):
            A[0, j] = basis[j](mp.mpf(1)); A[1, j] = basis[j](mp.mpf(R))
            A[2, j] = mp.quad(lambda r: basis[j](r)*r**2, pts)       # int omega r^{1+m} dr
            A[3, j] = mp.quad(lambda r: basis[j](r), pts)            # int omega r^{1-m} dr
        c = mp.lu_solve(A, rhs)
        E = mp.quad(lambda r: ((sum(c[j]*dbas[j](r) for j in range(4)))**2 +
                               (sum(c[j]*basis[j](r) for j in range(4)))**2/r**2)*r, pts)
        return P/E
    A = mp.matrix(4, 4); rhs = mp.matrix([1, 0, 0, 0])
    for j, p in enumerate(ps):
        A[0, j] = 1; A[1, j] = mp.mpf(R)**p; A[2, j] = Ipow(p+1+m); A[3, j] = Ipow(p+1-m)
    c = mp.lu_solve(A, rhs)
    E = mp.fsum(ci*cj*(pi_*pj+m*m)*Ipow(pi_+pj-1) for ci, pi_ in zip(c, ps) for cj, pj in zip(c, ps))
    return P/E

# ---------------------------------------------------------------- [4]
def sigma(m, G, CU, Rv=R, wall_only=False, prof=None):
    """|| Ubar |D^2 pi_m|_op || / ||grad pi_m||,  omega(R)=0 (pi_m' (R) = 0).  |D^2|_op = |D^2|_F/sqrt2 (real traceless sym).
    Ubar = min(G (r-1), C_U).  prof: optional list of (a,b,Ubar_const) pieces instead (element-weighted variant)."""
    mp.mp.dps = int(2.2*m) + 40
    e = mp.mpf(Rv)**(-2*m); be = mp.mpf(1); al = be*e                 # scale-free
    # g = al r^m + be r^-m ; g' ; g''
    terms_g = [(al, m), (be, -m)]
    def coef(k):   # returns list of (c, p) for g^(k)
        out = []
        for c, p in terms_g:
            cc = c
            for j in range(k): cc *= (p - j)
            out.append((cc, p - k))
        return out
    g0, g1, g2 = coef(0), coef(1), coef(2)
    # |D^2 phi|_F^2 = |g''|^2 + 2 m^2 |g'/r - g/r^2|^2 + |g'/r - m^2 g/r^2|^2    (phi = g e^{i m th})
    h1 = [(c, p-1) for c, p in g1] + [(-c, p-2) for c, p in g0]
    h2 = [(c, p-1) for c, p in g1] + [(-m*m*c, p-2) for c, p in g0]
    def sq(lst): return [(c1*c2, p1+p2) for c1, p1 in lst for c2, p2 in lst]
    F2 = sq(g2) + [(2*m*m*c, p) for c, p in sq(h1)] + sq(h2)            # sum c r^p
    def mom(lst, a, b, w):                                              # int w(r) sum c r^p r dr, w in {'1','(r-1)^2'}
        if w == 1: return mp.fsum(c*Ipow(p+1, a, b) for c, p in lst)
        return mp.fsum(c*(Ipow(p+3, a, b) - 2*Ipow(p+2, a, b) + Ipow(p+1, a, b)) for c, p in lst)
    if prof is None:
        rc = min(1 + mp.mpf(CU)/G, Rv)
        num = G**2*mom(F2, 1, rc, 2) + (CU**2*mom(F2, rc, Rv, 1) if rc < Rv else 0)
    else:
        num = mp.fsum(U**2*mom(F2, a, b, 1) if not callable(U) else U(mom, F2, a, b) for a, b, U in prof)
    den = mp.fsum(c*(pp*0 + 1)*0 for c, pp in [])  # placeholder
    # ||grad pi||^2 = int (|g'|^2 + m^2 |g|^2/r^2) r dr
    den = mom(sq(g1), 1, Rv, 1) + m*m*mom([(c, p-2) for c, p in sq(g0)], 1, Rv, 1)
    return mp.sqrt(num/(2*den))

def leak(m, r0, Rv=R):
    mp.mp.dps = int(2.2*m) + 40
    e = mp.mpf(Rv)**(-2*m); be = mp.mpf(1); al = be*e
    def E(a, b):
        # int (|g'|^2 + m^2|g|^2/r^2) r dr, g = al r^m + be r^-m  (closed form)
        s = 0
        for c1, p1 in [(al, m), (be, -m)]:
            for c2, p2 in [(al, m), (be, -m)]:
                s += c1*c2*(p1*p2 + m*m)*Ipow(p1+p2-1, a, b)
        return s
    return mp.sqrt(E(r0, Rv)/E(1, Rv))

if __name__ == '__main__':
    print("A7 / 72 -- a7_pressure.py  (mpmath; COMPUTED, not interval)")
    # [1]
    sol, (r, m, Rs, a, b, al, be) = neumann_form()
    g = al*r**m + be*r**(-m); gp = sp.diff(g, r)
    Q = sp.simplify((Rs*sp.conjugate(g.subs(r, Rs))*gp.subs(r, Rs) - sp.conjugate(g.subs(r, 1))*gp.subs(r, 1)).subs(sol))
    print("\n[1] Neumann data pi'(1) = -i m omega(1), pi'(R) = -i m omega(R)/R;  pi = alpha r^m + beta r^-m, m != 0:")
    print("    alpha =", sp.simplify(sol[al])); print("    beta  =", sp.simplify(sol[be]))
    for mv in [1, 2, 5]:
        for (av, bv) in [(1, 0), (0, 1), (1, 1), (1, -1)]:
            v = grad_pi_sq(mv, av, bv)
            eps = mp.mpf(R)**(-2*mv)
            ref = mv*(1+eps)/(1-eps) if (av, bv) == (1, 0) else None
            print(f"    m={mv} (a,b)=({av},{bv}):  ||grad pi||^2/2pi = {mp.nstr(v, 12)}" +
                  (f"   [m(1+e)/(1-e) = {mp.nstr(ref, 12)}]" if ref is not None else ""))
    print("    closed form (hand, 72 (P1)):  ||grad pi_m||^2/2pi = |m|/(1-e) [ (1+e)(|a|^2 + |b|^2) - 4 R^{-|m|} Re(a conj b) ],  e = R^{-2|m|}")
    for mv in [1, 2, 5]:
        eps = mp.mpf(R)**(-2*mv)
        for (av, bv) in [(0, 1), (1, 1), (1, -1)]:
            hand = mv/(1-eps)*((1+eps)*(av**2+bv**2) - 4*mp.mpf(R)**(-mv)*av*bv)
            print(f"      m={mv} (a,b)=({av},{bv}): hand {mp.nstr(hand, 12)}  vs  solve {mp.nstr(grad_pi_sq(mv, av, bv), 12)}")
    print("    m = 0: data pi_0'(1) = pi_0'(R) = 0 (no theta-derivative)  =>  pi_0 = const, grad pi_0 = 0 EXACTLY.")
    # [2]
    print("\n[2] Leray check  Delta u = -Au + grad pi  (random psi, psi=psi'=0 at 1 and R):")
    print("     m  omega(R)!=0  |omega(R)|    rel.id     <Au,grad pi>   (Au)_r(1)   (Au)_r(R)   green     ||grad pi||^2/||Du||^2")
    for mv in [0, 1, 2, 5]:
        for bn in [False, True]:
            d = leray_check(mv, bn)
            print(f"    {mv:2d}   {str(bn):5s}      {d['bR']:.2e}   {d['relid']:.1e}   {d['orth']:.1e}      {d['An1']:.1e}    {d['AnR']:.1e}   {d['green']:.1e}   {d['gam2']:.4f}")
    # [3]
    print("\n[3] gamma_m^2 (omega(R)=0; T, J0 and E alike), tau_m = gamma/sqrt(1-gamma^2), 1/sqrt(1-gamma^2):")
    gam = {}
    for mv in [0, 1, 2, 3, 4, 5, 6, 8, 10, 20, 52, 120, 264, 300]:
        g2 = gamma2(mv); gam[mv] = float(g2)
        t = float(mp.sqrt(g2/(1-g2))) if g2 < 1 else float('inf')
        print(f"    m={mv:4d}  gamma^2={float(g2):.6f}  tau={t:.4f}  1/sqrt(1-g^2)={float(1/mp.sqrt(1-g2)):.4f}" +
              (f"   [m/(3m-4) = {mv/(3*mv-4):.6f}]" if mv >= 2 else ""))
    gmax = max(gam.values())
    print(f"    sup_m gamma_m^2 = {gmax:.6f} at m = {max(gam, key=gam.get)}  (monotone decrease m >= 1 observed; INDICATIVE for the sup)")
    # [4]
    print("\n[4] sigma_m = ||Ubar |D^2 pi_m|_op|| / ||grad pi_m||, Ubar = min(G(r-1), C_U); and sigma_m*tau_m")
    tab = {}
    for (G, CU) in [(2.5, 1.75), (5.5, 1.75), (11.0, 1.75), (11.22, 1.75), (11.22, 2.1), (15, 1.75), (20, 2.1)]:
        best = (0, None)
        row = []
        for mv in [1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 52, 100, 264, 600]:
            s = float(sigma(mv, G, CU))
            g2 = gam.get(mv, None)
            if g2 is None: g2 = float(gamma2(mv)); gam[mv] = g2
            st = s*np.sqrt(g2/(1-g2)); row.append((mv, s, st))
            if st > best[0]: best = (st, mv)
        tab[(G, CU)] = best
        print(f"    G={G:6.2f} C_U={CU:4.2f}: " + "  ".join(f"m{mv}:{s:.3g}/{st:.3g}" for mv, s, st in row[:9]))
        print(f"                           " + "  ".join(f"m{mv}:{s:.3g}/{st:.3g}" for mv, s, st in row[9:]) +
              f"   => sup_m sigma*tau = {best[0]:.4g} (m={best[1]})")
    # tail-only (m > M_w = 263) and core-low-m (m <= M_w) splits for 54's headline wall G_full = 11, C_U = 1.75
    sT = max(float(sigma(mv, 11.0, 1.75))*np.sqrt(gam.get(mv, float(gamma2(mv)))) for mv in [264, 300, 600])
    print(f"    54 headline (G_full,w = 11, C_U = 1.75): tail modes m > 263: sup sigma_m*gamma_m = {sT:.4g};  "
          f"core modes m <= 263: sup sigma_m = {max(float(sigma(mv, 11.0, 1.75)) for mv in [1,2,3,5,10,52,263]):.4g}")
    # [5]
    print("\n[5] leak_m(r0) = ||grad pi_m||_{r>r0}/||grad pi_m||, and leak*tau:")
    for r0 in [1.5, 4, 50]:
        vals = [(mv, float(leak(mv, r0))) for mv in [1, 2, 3, 5, 10, 52]]
        lt = max(l*np.sqrt(gam[mv]/(1-gam[mv])) for mv, l in vals)
        print(f"    r0={r0:5.1f}: " + "  ".join(f"m{mv}:{l:.3e}" for mv, l in vals) + f"   sup_m leak*tau = {lt:.4e}")
    # cutoff chi: quintic smoothstep from a=50 to b=98
    a0, b0 = 50.0, 98.0; w = b0 - a0
    d1 = 15/8/w; d2 = (10/np.sqrt(3))/w**2            # sup|S'|/w, sup|S''|/w^2, S = 6t^5-15t^4+10t^3
    lapc = d2 + d1/a0
    l50 = max(float(leak(mv, a0))*np.sqrt(gam[mv]/(1-gam[mv])) for mv in [1, 2, 3, 5, 10, 52])
    print(f"\n    cutoff chi (quintic smoothstep, 0 on r<={a0}, 1 on r>={b0}):  sup|chi'| = {d1:.5f},  sup|Delta chi| <= {lapc:.3e}")
    print(f"    ||Delta(chi v)|| <= (1 + {l50:.4f}) ||A v|| + {2*d1:.5f} ||grad v|| + {lapc:.3e} ||v||      (72 Lemma B)")
    print(f"    [with ||Delta v|| instead of ||A v||: ||Delta(chi v)|| <= ||Delta v|| + {2*d1:.5f}||grad v|| + {lapc:.3e}||v||]")
    print(f"    sup_(98<=r<=100)|v| <= pi^(-1/2) ||v||^(1/2) ||Delta(chi v)||^(1/2)   (58, c_E = 1; chi v in H^1_0(D))")
