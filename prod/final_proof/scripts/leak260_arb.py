"""241: arb certification of the Pi_2 / Pi_1 per-mode constants of 230 (S2-supported ring data), m = 0..M0, plus the
analytic m-tail majorant for m > M0 (241 §1).  All quantities are closed forms evaluated in python-flint arb (ball arithmetic):
  - radial integrals on the ramp [rho_a, rho_b] via t = log(r/rho_a)/L: integrands poly(t)*exp(a t), exact antiderivatives;
  - biharmonic extension energies via an arb 4x4 solve + closed-form power integrals.
Conventions = 230 (leak230.py / leak230_m0.py / leak230_exact.py): Y_c test space V(D2), D2 = (1, 100);
  m = 0: v = V e_th, V(1) = 0, edge 'D' = V(R2) = 0 with the flux psi_0(R2) FREE (= 0F, BASIS_SPEC R-100) or 'N' = V(R2) free;
  m >= 1: stream eta, eta = eta' = 0 at 1 and R2 (BASIS_SPEC R-100).
Outputs per m: kappa_m, g_m (exact, = dist_{L2}(chit2 r^-m, span r^{+-m}) for m >= 1), ||Pi2||_m = kappa g, loc-coefficient
kappa*loc, and ||Pi1||_m: m = 0 EXACT (2x2 quotient eigenproblem, closed form), m >= 1 upper bound with beta := G (quotient norm <= full).
usage: CUT=5|3 python3 leak260_arb.py [M0=20] [prec_bits=600]   (260: CUT=5 = C2 smootherstep ramp; CUT=3 reproduces 241)"""
import sys, os
from flint import arb as _a
CUT = int(os.environ.get('CUT', '5'))
SP1 = _a(3)/2 if CUT == 3 else _a(15)/8      # sup s'
from flint import arb, arb_mat, ctx
M0 = int(sys.argv[1]) if len(sys.argv) > 1 else 20
ctx.prec = int(sys.argv[2]) if len(sys.argv) > 2 else 600
PI = arb.pi()
R2, a0, a1 = arb(100), arb(20), arb(24)
ra, rb = arb('28.9'), arb('34.7')
L = (rb/ra).log()

# ---------- poly(t)*exp(a t) algebra: expression = {a_key: (a_value, [c0, c1, ...])}
def pe(a, coeffs): return {a[0]: (a[1], list(coeffs))}
def padd(p, q):
    r = {k: (v[0], list(v[1])) for k, v in p.items()}
    for k, (a, c) in q.items():
        if k in r:
            c0 = r[k][1]; n = max(len(c0), len(c))
            r[k] = (a, [(c0[i] if i < len(c0) else arb(0)) + (c[i] if i < len(c) else arb(0)) for i in range(n)])
        else: r[k] = (a, list(c))
    return r
def pmulp(p, q):
    r = {}
    for k1, (a1_, c1) in p.items():
        for k2, (a2_, c2) in q.items():
            c = [arb(0)]*(len(c1) + len(c2) - 1)
            for i, x in enumerate(c1):
                for j, y in enumerate(c2): c[i+j] += x*y
            r = padd(r, {k1 + k2: (a1_ + a2_, c)})
    return r
def pscale(p, s): return {k: (a, [x*s for x in c]) for k, (a, c) in p.items()}
def antider(p):
    """F with F' = p and F(0) = 0."""
    r = {}; const = arb(0)
    for k, (a, c) in p.items():
        if k == 0:
            q = [arb(0)] + [c[i]/(i+1) for i in range(len(c))]
            r = padd(r, {0: (a, q)})
        else:
            # q' + a q = p  => q = sum_i (-1)^i p^(i) / a^(i+1)
            n = len(c); q = [arb(0)]*n; d = list(c); sgn = 1
            for i in range(n):
                for j in range(len(d)): q[j] += sgn*d[j]/a**(i+1)
                d = [d[j]*j for j in range(1, len(d))]; sgn = -sgn
                if not d: break
            r = padd(r, {k: (a, q)})
            const -= q[0]
    return padd(r, {0: (arb(0), [const])})
def peval(p, t):
    s = arb(0)
    for k, (a, c) in p.items():
        v = arb(0)
        for x in reversed(c): v = v*t + x
        s += v*(a*t).exp()
    return s
def pint01(p): return peval(antider(p), arb(1))
# ramp: s(t) = 3t^2 - 2t^3, chit2 = s, dchit2/dr = s'(t)/(r L), r = ra e^{L t}, dr = r L dt
S_ = pe((0, arb(0)), [0, 0, 3, -2] if CUT == 3 else [0, 0, 0, 10, -15, 6]); dS = pe((0, arb(0)), [0, 6, -6] if CUT == 3 else [0, 0, 30, -60, 30])
def rpow(k):
    """r^k as poly-exp in t (k integer): ra^k e^{k L t}; key = k."""
    return {k: (k*L, [ra**k if k >= 0 else 1/ra**(-k)])}
def ramp_int(f, k):
    """int_{ra}^{rb} f(t) r^k dr, f poly-exp in t:  = int_0^1 f(t) r^{k+1} L dt."""
    return pint01(pmulp(f, rpow(k+1)))*L
def pw_int(k, a, b):
    """int_a^b r^k dr (k integer)"""
    return (b/a).log() if k == -1 else (b**(k+1) - a**(k+1))/(k+1)

# ---------- m = 0 (azimuthal V; energy 2pi int (V'^2 + V^2/r^2) r dr; E-L solutions r -+ c/r)
def m0(edge):
    sg = -1 if edge == 'D' else 1
    u1 = lambda r: r - 1/r; du1 = lambda r: 1 + 1/r**2
    u2 = lambda r: r + sg*R2**2/r; du2 = lambda r: 1 - sg*R2**2/r**2
    def bform(u, du, c, lo, hi):          # energy of c*u on [lo,hi] (E-L solution): 2pi [r u u']_lo^hi * c^2
        return 2*PI*c*c*(hi*u(hi)*du(hi) - lo*u(lo)*du(lo))
    def ext_energy(Vi, Vo):               # min energy with V = data on S2 given only via its end values: inner + outer pieces
        A = Vi/u1(a0); B = Vo/u2(a1)
        return bform(u1, du1, A, arb(1), a0) + bform(u2, du2, B, a1, R2)
    # kappa0: t = 1/(2 pi r) on S2
    E_S = 2*PI*(1/(4*PI*PI))*pw_int(-3, a0, a1)*2        # V'^2 + V^2/r^2 = 2/(4pi^2 r^4); times r
    kap2 = E_S + ext_energy(1/(2*PI*a0), 1/(2*PI*a1)); kap = kap2.sqrt()
    # g(V) = 2pi int chit2' V r dr ; Green: K V_g = g, V_g(r) = u1(r) * Cin (r <= ra), u2(r) * Cout (r >= rb)
    Wd = -2*(R2**2 - 1) if edge == 'D' else 2*(R2**2 + 1)   # Green of 2pi[-(rV')' + V/r]: G(r,s) = u1(<) u2(>) / (2pi Wd) > 0
    # w dr = 2pi chit2' r dr = 2pi s'(t) r dt ... with u1: int w u1 dr = 2pi int s'(t) (r^2 - 1) dt
    wu1 = pscale(padd(pmulp(dS, rpow(2)), pscale(dS, arb(-1))), 2*PI)          # integrand in t (dt) of w u1 dr
    wu2 = pscale(padd(pmulp(dS, rpow(2)), pscale(dS, sg*R2**2)), 2*PI)         # of w u2 dr
    F = antider(wu1)
    I = pint01(pmulp(wu2, F))                                                  # int_{s<r} w(r)u2(r) w(s)u1(s)
    G = 2*I/(2*PI*Wd)                                                          # g0^2
    Iu2 = pint01(wu2); Iu1 = pint01(wu1)
    Cin = Iu2/(2*PI*Wd)                                                        # V_g = Cin*u1 on [1, ra]
    # checks: G = Cin-type consistency is internal; quotient-class data of b on S2: V_g = Cin u1
    # beta = ||b||_W^2 = energy of Cin u1 on [1,24] + outer min extension of V(24) = Cin u1(24)
    beta = bform(u1, du1, Cin, arb(1), a1) + bform(u2, du2, Cin*u1(a1)/u2(a1), a1, R2)
    # gamma = <a, b>_W = g(t_hat), t_hat outer piece = B u2 on [24, R2], B = t(24)/u2(24)
    B = (1/(2*PI*a1))/u2(a1); gamma = B*Iu2
    alpha = kap2
    tr = G*alpha - 2*gamma; det = gamma**2 - alpha*beta
    lam = (tr + (tr*tr - 4*det).sqrt())/2
    loc2 = 2*PI*ramp_int(pmulp(dS, dS), -1)/L**2             # ||chit2'||^2 = 2pi int s'^2/(r L)^2 r dr
    return dict(kappa=kap, g=G.sqrt(), Pi2=kap*G.sqrt(), Pi1=(1 + lam).sqrt(), loc=kap*loc2.sqrt(),
                alpha=alpha, beta=beta, gamma=gamma, G=G, Cin=Cin)

# ---------- m >= 1 (stream eta e^{i m th}; energy 2pi int |Delta_m eta|^2 r dr, clamped at 1 and R2)
def basis(m):
    if m == 1:
        f = [lambda r: r, lambda r: 1/r, lambda r: r**3, lambda r: r*r.log()]
        df = [lambda r: arb(1), lambda r: -1/r**2, lambda r: 3*r**2, lambda r: r.log() + 1]
        lap = [(0, None), (0, None), (8, 1), (2, -1)]      # Delta_m f = coef * r^pow
    else:
        f = [lambda r: r**m, lambda r: 1/r**m, lambda r: r**(m+2), lambda r: r**(2-m) if m <= 2 else 1/r**(m-2)]
        df = [lambda r: m*r**(m-1), lambda r: -m/r**(m+1), lambda r: (m+2)*r**(m+1),
              lambda r: arb(0) if m == 2 else (2-m)/r**(m-1)]
        lap = [(0, None), (0, None), (4*(m+1), m), (4*(1-m), -m)]
    return f, df, lap
def ext(m, a, b, va, da, vb, db):
    f, df, lap = basis(m)
    M = arb_mat([[g(a) for g in f], [g(a) for g in df], [g(b) for g in f], [g(b) for g in df]])
    c = M.solve(arb_mat([[va], [da], [vb], [db]]))
    terms = [(c[i, 0]*lap[i][0], lap[i][1]) for i in range(4) if lap[i][1] is not None]   # lap = sum coef r^pow
    E = arb(0)
    for (x, p) in terms:
        for (y, q) in terms: E += x*y*pw_int(p + q + 1, a, b)
    return 2*PI*E, terms
def mpos(m):
    phi = lambda r: (r**m - 1/r**m)/(4*PI*m); dphi = lambda r: (r**(m-1) + 1/r**(m+1))/(4*PI)
    Ein, _ = ext(m, arb(1), a0, arb(0), arb(0), phi(a0), dphi(a0))
    Eout, lap_out = ext(m, a1, R2, phi(a1), dphi(a1), arb(0), arb(0))
    kap2 = Ein + Eout; kap = kap2.sqrt()
    # g_m exact: dist in L2(D2, 2pi r dr) of f = chit2 r^-m from span{r^m, r^-m}
    ff = 2*PI*(ramp_int(pmulp(S_, S_), 1 - 2*m) + pw_int(1 - 2*m, rb, R2))
    bp = 2*PI*(ramp_int(S_, 1) + pw_int(1, rb, R2))                 # <f, r^m>
    bm = 2*PI*(ramp_int(S_, 1 - 2*m) + pw_int(1 - 2*m, rb, R2))     # <f, r^-m>
    Gpp, Gpm, Gmm = 2*PI*pw_int(2*m+1, arb(1), R2), 2*PI*pw_int(1, arb(1), R2), 2*PI*pw_int(1-2*m, arb(1), R2)
    Gm = arb_mat([[Gpp, Gpm], [Gpm, Gmm]]); bb = arb_mat([[bp], [bm]])
    sol = Gm.solve(bb); G = ff - (bb[0, 0]*sol[0, 0] + bb[1, 0]*sol[1, 0])
    crude = ff.sqrt()
    # gamma = g(t_hat) = -2pi int chit2 r^-m Delta_m t_hat r dr over [ra, R2] (t_hat = outer min extension)
    gam = arb(0)
    for (x, p) in lap_out:
        gam += x*(ramp_int(S_, p - m + 1) + pw_int(p - m + 1, rb, R2))
    gam = -2*PI*gam
    alpha, beta = kap2, G                                          # beta <= G (quotient norm <= H norm): upper bound
    tr = G*alpha - 2*gam; det = gam**2 - alpha*beta
    lam = (tr + (tr*tr - 4*det).sqrt())/2
    loc2 = 2*2*PI*ramp_int(pmulp(dS, dS), -1 - 2*m)/L**2           # 2 ||r^-m chit2'||^2
    return dict(kappa=kap, g=G.sqrt(), gcrude=crude, Pi2=kap*G.sqrt(), Pi1=(1 + lam).sqrt(), loc=kap*loc2.sqrt(),
                gamma=gam, tri=1 + kap*G.sqrt())

def ub(x): return float(x.mid() + x.rad())
if __name__ == '__main__':
    print(f"prec {ctx.prec} bits; L = {L.str(8)}")
    for e in ('D', 'N'):
        d = m0(e)
        print(f"m=0 {e}: kappa {d['kappa'].str(8)} g {d['g'].str(8)} ||Pi2|| {d['Pi2'].str(8)} ||Pi1|| {d['Pi1'].str(8)} "
              f"loc-coef {d['loc'].str(6)}  [alpha {d['alpha'].str(5)} beta {d['beta'].str(5)} gamma {d['gamma'].str(5)}]", flush=True)
    worst = {}
    for m in range(1, M0 + 1):
        d = mpos(m)
        print(f"m={m:2d}: kappa {d['kappa'].str(8)} g {d['g'].str(8)} (crude {d['gcrude'].str(5)}) ||Pi2|| {d['Pi2'].str(8)} "
              f"||Pi1||<= {ub(d['Pi1']):.6f} tri {ub(d['tri']):.6f} loc-coef {ub(d['loc']):.6f} rad(Pi2) {float(d['Pi2'].rad()):.1e}", flush=True)
        for k in ('Pi2', 'Pi1', 'tri', 'loc'): worst[k] = max(worst.get(k, 0), ub(d[k]))
    print("max over 1..M0:", {k: round(v, 6) for k, v in worst.items()})

# ---------- analytic m-tail (241 §1.2), valid for every m >= 3 (used for m > M0); evaluated in arb
def tail(m):
    s = a1; m_ = arb(m)
    Eo = (m_ - 1)*s**(2*m - 2)/PI                               # exact energy of the decaying biharmonic extension on [24, inf)
    sup_in = (a0**(m-1))*(arb('0.3')/(2*PI) + a0*arb('0.075')/(4*PI*m_))   # |Delta_m(phi zeta_in)| on [10,20]
    Ein = sup_in*(PI*(a0**2 - arb(100))).sqrt()
    sup_cut = (s**(2*m)/(4*PI))/arb(50)**m*(1 + arb(2500)/s**2)*(2*m_*arb('0.03')/50 + arb('0.0024') + arb('0.03')/50)
    cut = sup_cut*(PI*(R2**2 - arb(2500))).sqrt()
    kap = Eo.sqrt() + Ein + cut
    g = (PI/(m_ - 1)).sqrt()/ra**(m - 1)
    g_free_extra = (2*PI*R2.log()).sqrt()/R2**(m - 1)
    loc = (2*PI/m_).sqrt()*(SP1/L)/ra**m
    eps = (Ein + cut)/Eo.sqrt()
    return dict(Pi2=kap*g, Pi2free=kap*(g + g_free_extra), loc=kap*loc, eps=eps,
                geo=(a1/ra)**(m-1), geoloc=SP1*arb(2).sqrt()/(L*ra)*(a1/ra)**(m-1))
if __name__ == '__main__':
    print("tail majorant (m >= 3 valid; compare exact at m <= 20):")
    for m in (3, 5, 10, 20, 21, 22, 25, 30, 40, 60, 100, 200):
        t = tail(m)
        print(f"m={m:3d}: Pi2 <= {ub(t['Pi2']):.4e} (free edge {ub(t['Pi2free']):.4e}); geo (24/28.9)^(m-1) = {ub(t['geo']):.4e}; "
              f"eps = {ub(t['eps']):.3e}; loc-coef <= {ub(t['loc']):.4e}")
