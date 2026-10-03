"""240: rigorous (arb, python-flint) certification of c1 = sup_m ||Pi_1||_m on ring data z supported in S2 = [20,24], Y_c = dual of V(D2).
Exact per-mode formula (230 §2, Riesz/2x2): with a = min-energy extension of t_m (Riesz class of A_m), b~ = Riesz vector of g_m,
b = P_W b~ (W = Riesz classes of S2-supported functionals):
   ||Pi_1||_m^2 = 1 + lam_max,  lam_max = (T + sqrt(T^2 + 4 D))/2,  T = G k^2 - 2 ab,  D = k^2 bb - ab^2,
   k^2 = <a,a>, G = <b~,b~> = ||g_m||^2, ab = <a,b~> = g_m(a), bb = <b,b>.
(Q = -(a b* + b a*) + G a a* has nonzero spectrum = spec(C M), C = [[G,-1],[-1,0]], M = Gram(a,b).)
m = 0 in velocity form V e_th (0F: V(1)=0, V(R2)=0 or free, flux psi0(R2) free); m >= 1 stream form eta e^{im th},
eta = eta' = 0 at r=1 and (edge 'D') at R2, or free at R2 (edge 'N'). Every quantity is a closed form (exp-polynomial antiderivatives
in t = log(r/rho_a)/L) or one acb.integral of an entire integrand (m=0 G). Tail m > M: triangle 1 + kappa_m g_m with an explicit
cut-off extension (ramps [19,20], [24,25], cubic smoothstep) and g_m <= ||chit2 r^-m||_{L2(r>rho_a)}; monotone in m.
usage: OMP_NUM_THREADS=1 CUT=5|3 python3 c1_260_arb.py [M=30]   (260: CUT=5 = C2 smootherstep partition ramp; CUT=3 reproduces 240)"""
import sys, os
CUT = int(os.environ.get('CUT', '5'))
from flint import arb, acb, ctx
M = int(sys.argv[1]) if len(sys.argv) > 1 else 30
ctx.prec = 3000
R = arb(100); a0, a1 = arb(20), arb(24); ra, rb = arb('28.9'), arb('34.7')
L = (rb/ra).log(); pi = arb.pi(); tpi = 2*pi

# ---- polynomial helpers: P as list of arb coefficients (P[k] t^k)
def pder(P): return [k*P[k] for k in range(1, len(P))] or [arb(0)]
def peval(P, t): return sum((P[k]*t**k for k in range(len(P))), arb(0))
def pmul(P, Q):
    out = [arb(0)]*(len(P)+len(Q)-1)
    for i, p in enumerate(P):
        for j, q in enumerate(Q): out[i+j] += p*q
    return out
def IPt(P, c, t):
    """int_0^t P(s) e^{c s} ds, exact."""
    if c == 0:
        return sum((P[k]*t**(k+1)/(k+1) for k in range(len(P))), arb(0))
    def anti(x):
        s, D, sg, ck = arb(0), P, 1, c
        while any(d != 0 for d in D):
            s += sg*peval(D, x)/ck; D = pder(D); sg = -sg; ck = ck*c
        return (c*x).exp()*s
    return anti(t) - anti(arb(0))
IP = lambda P, c: IPt(P, c, arb(1))
S3 = [arb(0), arb(0), arb(3), arb(-2)] if CUT == 3 else [arb(0), arb(0), arb(0), arb(10), arb(-15), arb(6)]   # chit2 = s(t)
S3sq = pmul(S3, S3)
Pw = pder(S3)                                    # dchit2/dt = s'(t)
def J(p, sq=False):
    """int_{ra}^{rb} chit2^(1 or 2) r^p dr = L ra^{p+1} int_0^1 S(t) e^{(p+1)L t} dt."""
    return L*ra**(p+1)*IP(S3sq if sq else S3, (p+1)*L)
def pint(p, lo, hi):
    return (hi.log() - lo.log()) if p == -1 else (hi**(p+1) - lo**(p+1))/(p+1)

# ================= m = 0, velocity form =================
def m0(edge):
    sg = -1 if edge == 'D' else 1
    u1 = lambda r: r - 1/r; du1 = lambda r: 1 + 1/r**2
    u2 = lambda r: r + sg*R**2/r; du2 = lambda r: 1 - sg*R**2/r**2
    pW = tpi*(2*(R**2 - 1) if edge == 'D' else -2*(R**2 + 1))      # p*(u1 u2' - u1' u2), p = 2 pi r
    tau = lambda r: 1/(tpi*r); dtau = lambda r: -1/(tpi*r**2)
    A = tau(a0)/u1(a0); B = tau(a1)/u2(a1)
    k2 = tpi*(a0*tau(a0)*A*du1(a0) + (a1*tau(a1)*dtau(a1) - a0*tau(a0)*dtau(a0)) - a1*tau(a1)*B*du2(a1))
    # int w f dr = 2pi int_0^1 Pw(t) r f(r) dt; r u2 = r^2 + sg R^2
    Iwu2 = tpi*(ra**2*IP(Pw, 2*L) + sg*R**2*IP(Pw, 0))
    beta = -Iwu2/pW                                   # b~ = beta u1 on r < ra
    ab = B*Iwu2
    F = lambda t: tpi*(ra**2*IPt(Pw, 2*L, t) - IPt(Pw, 0, t))      # int_{ra}^{r(t)} w u1 ds
    ctx.prec = 200
    Lc, rac, Rc, pWc = acb(L), acb(ra), acb(R), acb(pW)
    def Fc(t):   # complex version of F for acb.integral (entire)
        def ipt(c, t):
            P = [acb(x) for x in Pw]
            if c == 0: return sum((P[k]*t**(k+1)/(k+1) for k in range(len(P))), acb(0))
            def anti(x):
                sm, D, sg, ck = acb(0), P, 1, c
                while len(D) and any(d != 0 for d in D):
                    sm += sg*sum((D[k]*x**k for k in range(len(D))), acb(0))/ck
                    D = [k*D[k] for k in range(1, len(D))]; sg = -sg; ck = ck*c
                return (c*x).exp()*sm
            return anti(t) - anti(acb(0))
        return 2*acb.pi()*(rac**2*ipt(2*Lc, t) - ipt(0, t))
    f = lambda t, an: sum((acb(Pw[k])*t**k for k in range(len(Pw))), acb(0))*(rac**2*(2*Lc*t).exp() + sg*Rc**2)*Fc(t)
    I = acb.integral(f, 0, 1)
    G = (2*(-1/pWc)*2*acb.pi()*I).real
    ctx.prec = 3000
    G = arb(G)
    bb = tpi*a1*beta**2*u1(a1)*du1(a1)
    if edge == 'D':
        c = beta*u1(a1)/u2(a1); bb += -tpi*a1*c**2*u2(a1)*du2(a1)
    else:
        c = beta*u1(a1)/u2(a1); bb += -tpi*a1*c**2*u2(a1)*du2(a1)
    return k2, G, ab, bb

# ================= m >= 1, stream form =================
def basis(m):
    if m == 1:
        f = [lambda r: r, lambda r: 1/r, lambda r: r**3, lambda r: r*r.log()]
        d = [lambda r: arb(1), lambda r: -1/r**2, lambda r: 3*r**2, lambda r: r.log() + 1]
        lapc = (arb(8), arb(2))      # Delta r^3 = 8 r, Delta r log r = 2/r
    else:
        f = [lambda r: r**m, lambda r: r**-m, lambda r: r**(m+2), lambda r: r**(2-m)]
        d = [lambda r: m*r**(m-1), lambda r: -m*r**(-m-1), lambda r: (m+2)*r**(m+1), lambda r: (2-m)*r**(1-m)]
        lapc = (arb(4*(m+1)), arb(4*(1-m)))
    return f, d, lapc
def solve4(Mx, v):
    from flint import arb_mat
    return arb_mat(Mx).solve(arb_mat([[x] for x in v]))
def ext(m, a, b, va, da, vb, db):
    """E-L (Delta^2 = 0) piece on [a,b] with clamped data; returns (energy, A, B) with Delta eta = A r^m + B r^-m."""
    f, d, (l3, l4) = basis(m)
    c = solve4([[g(a) for g in f], [g(a) for g in d], [g(b) for g in f], [g(b) for g in d]], [va, da, vb, db])
    A, B = c[2, 0]*l3, c[3, 0]*l4
    E = tpi*(A*A*pint(2*m+1, a, b) + 2*A*B*pint(1, a, b) + B*B*pint(1-2*m, a, b))
    return E, A, B
def mge1(m, edge):
    phi = lambda r: (r**m - r**-m)/(4*pi*m); dphi = lambda r: (r**(m-1) + r**(-m-1))/(4*pi)
    Ein, _, _ = ext(m, arb(1), a0, arb(0), arb(0), phi(a0), dphi(a0))
    fr = J(1) + pint(1, rb, R); fm = J(1-2*m) + pint(1-2*m, rb, R)          # <f, r^m>, <f, r^-m>  (r dr)
    ff = J(1-2*m, sq=True) + pint(1-2*m, rb, R)
    if edge == 'N':
        k2 = Ein; G = tpi*ff; return k2, G, arb(0), arb(0)
    Eout, A, B = ext(m, a1, R, phi(a1), dphi(a1), arb(0), arb(0))
    k2 = Ein + Eout
    ab = -tpi*(A*fr + B*fm)
    g11, g12, g22 = pint(2*m+1, arb(1), R), pint(1, arb(1), R), pint(1-2*m, arb(1), R)
    det = g11*g22 - g12**2
    al = (g22*fr - g12*fm)/det; be = (g11*fm - g12*fr)/det               # q = al r^m + be r^-m
    G = tpi*(ff - al*fr - be*fm)
    # b~ on [1, ra]: Delta eta = q, eta(1) = eta'(1) = 0
    f, d, (l3, l4) = basis(m)
    pa, pb = al/l3, be/l4                                                 # particular coefficients of basis[2], basis[3]
    rhs = [-(pa*f[2](arb(1)) + pb*f[3](arb(1))), -(pa*d[2](arb(1)) + pb*d[3](arb(1)))]
    h = solve4([[f[0](arb(1)), f[1](arb(1))], [d[0](arb(1)), d[1](arb(1))]], rhs)
    co = [h[0, 0], h[1, 0], pa, pb]
    v24 = sum((co[i]*f[i](a1) for i in range(4)), arb(0)); d24 = sum((co[i]*d[i](a1) for i in range(4)), arb(0))
    bb = tpi*(al*al*pint(2*m+1, arb(1), a1) + 2*al*be*pint(1, arb(1), a1) + be*be*pint(1-2*m, arb(1), a1))
    Eo, _, _ = ext(m, a1, R, v24, d24, arb(0), arb(0)); bb += Eo
    return k2, G, ab, bb
def pi1(k2, G, ab, bb):
    T = G*k2 - 2*ab; D = k2*bb - ab**2
    lam = (T + (T*T + 4*D).sqrt())/2
    return (1 + lam).sqrt(), (k2*G).sqrt()
def tail_bound(m):
    """kappa_m g_m <= explicit (cut-off extension eta = phi_m zeta; |zeta'| <= 3/2, |zeta''| <= 6 on unit ramps)."""
    c_out = arb(25)**m*(arb(3)/(2*pi*25) + (arb(6) + arb(1.5)/24)/(4*pi*m))       # sup |Delta_m (phi zeta)| on [24,25]
    c_in = arb(20)**m*(arb(3)/(2*pi*19)*(arb(20)/19)**0 + (arb(6) + arb(1.5)/19)/(4*pi*m))  # on [19,20] (|phi'|<=20^{m-1}/(2pi) <= 20^m/(2pi 19))
    kap = (tpi*25).sqrt()*c_out + (tpi*20).sqrt()*c_in
    g = (tpi*ra**(2-2*m)/(2*m-2)).sqrt()
    return kap*g
if __name__ == '__main__':
    print(f"L = {L.str(10)}")
    for e in ('D', 'N'):
        k2, G, ab, bb = m0(e)
        p1, p2 = pi1(k2, G, ab, bb)
        print(f"m=0 edge {e}: kappa0 {k2.sqrt().str(8, radius=False)} g0 {G.sqrt().str(8, radius=False)} ab {ab.str(8, radius=False)} bb {bb.str(8, radius=False)}")
        print(f"      ||Pi1|| in {p1.str(12)}   ||Pi2|| = kappa g in {p2.str(10)}", flush=True)
    for e in ('D', 'N'):
        worst = arb(0); wm = None
        for m in range(1, M+1):
            k2, G, ab, bb = mge1(m, e)
            p1, p2 = pi1(k2, G, ab, bb)
            if m <= 5 or m % 5 == 0:
                print(f"m={m:3d} edge {e}: kappa {k2.sqrt().str(6, radius=False)} g {G.sqrt().str(6, radius=False)} bb/G {(bb/G).str(5, radius=False) if G != 0 else '-'}"
                      f"  ||Pi1|| <= {arb(p1.upper()).str(10, radius=False)}  kappa g {p2.str(5, radius=False)}", flush=True)
            if p1.upper() > worst: worst = arb(p1.upper()); wm = m
        print(f"edge {e}: sup_{{1<=m<={M}}} ||Pi1||_m <= {worst.str(10, radius=False)} (m={wm})")
    tb = tail_bound(M+1)
    print(f"tail m >= {M+1}: kappa_m g_m <= {arb(tb.upper()).str(6, radius=False)} (monotone decreasing in m) => ||Pi1||_m <= {arb((1+tb).upper()).str(8, radius=False)}")
