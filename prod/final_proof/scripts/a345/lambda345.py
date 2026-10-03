"""337: arb certification of the route-B c-pairing constant Lambda (336) in the H weight e^{eta^2/4}, uniform over s >= s_k.
B_i(k,k) = <L(P_i k), L k>_H,  P_1 k = c k, P_2 k = c' k (== 0 by parity), P_3 k = b k';  ratio |B_i| / Q(w), Q(w) = -<Lw,w>_H.
Basis: phi_n = G^(n)/||G^(n)||_H, n odd >= 3 (odd flux-free class); L phi_n = -lam_n phi_n, lam_n = (n-1)/2; Q = sum lam^3 k_n^2.
Coefficients: h_{1+xi} = sum_j xi^j/j! G^(2j) (heat semigroup, exact) =>
   c(x) = Aeff sum_{j=1..J} (xi0 x)^j/j! G^(2j) + sum_n Aeff a_n x^{n/2} G^(n) + r_J,   x = e^{-s}
   b(x) = -xi0 x Aeff sum_{j=0..J} (xi0 x)^j/j! G^(2j+1) - sum_n (n/2) Aeff a_n x^{n/2} G^(n-1) + rb_J
All Galerkin entries / Gram integrals are exact Gaussian moments (arb).  Tail (modes > N): split z = u + v,
   |B| <= mu Q_u + alpha sqrt(Q_u Q_v) + tau Q_v,  alpha from exact Gram of Pi_> L(P u) and Pi_> P* L^2 u, tau from sup norms.
x-cells: Weyl perturbation from the cell centre (per-mode spectral norms).  Remainder r_J booked by a crude rigorous row.
usage: python3 lambda337.py [NTOP] [KCELLS]
"""
import sys, json, math, time, os
from fractions import Fraction as Fr
import numpy as np
from flint import arb, arb_poly, arb_mat, ctx
ctx.prec = 256; t0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
NTOP = int(sys.argv[1]) if len(sys.argv) > 1 else 61; KC = int(sys.argv[2]) if len(sys.argv) > 2 else 40
tr = json.load(open(os.path.join(HERE, '..', 'a327', 'trace_R300_ledger.json')))
pi = arb.pi(); nu = arb(2)/65; D = arb(repr(float(tr['D']))); Aeff = D/(4*pi*nu).sqrt()
R0 = arb(300); xi0 = arb(os.environ.get('XV345', '29.9'))/R0; e0 = 1/R0.sqrt()
MODES = dict((int(a), b) for a, b in (kv.split(':') for kv in os.environ.get('MODES345', '4:0.4949,6:0.6395,8:0.2206,10:0.02878,12:0.00126').split(',') if kv)); J = 6
MODES = {n: arb(v) for n, v in MODES.items()}
# ---- G^(n) = p_n(eta) e^{-eta^2/4}, p_{n+1} = p_n' - eta/2 p_n (exact rationals) ----
NMAX = NTOP + 20
P = [[Fr(1)]]
for n in range(NMAX):
    p = P[-1]; q = [Fr(0)]*(len(p) + 1)
    for i, a in enumerate(p):
        if i: q[i-1] += i*a
        q[i+1] -= a/2
    P.append(q)
AP = [arb_poly([arb(a.numerator)/a.denominator for a in p]) for p in P]
eta = arb_poly([0, 1])
def mom(a, K):  # int eta^k e^{-a eta^2}, k = 0..K
    out = []; s = (pi/a).sqrt(); m = s
    for k in range(K + 1):
        if k % 2: out.append(arb(0))
        else:
            out.append(m); m = m*(k + 1)/(2*a)
    return out
MOM = {}
def integ(poly, a):
    key = str(a); K = poly.degree()
    if key not in MOM or len(MOM[key]) <= K: MOM[key] = mom(a, K + 40)
    M = MOM[key]; return sum((poly[k]*M[k] for k in range(0, K + 1, 2)), arb(0))
nrm = [(2*pi.sqrt()*arb.fac_ui(n)/arb(2)**n).sqrt() for n in range(NMAX)]   # ||G^(n)||_H
NS = list(range(3, NTOP + 1, 2)); N = len(NS); lam = [arb(n - 1)/2 for n in NS]; lst = arb(NTOP + 1)/2   # lam_{N+1}
CM = list(range(2, 13, 2)); BM = list(range(1, 14, 2))
def gam(x):   # c = sum gam_m G^(m)
    g = {m: arb(0) for m in CM}
    for j in range(1, J + 1): g[2*j] += Aeff*(xi0*x)**j/arb.fac_ui(j)
    for n, a in MODES.items(): g[n] += Aeff*a*x**(n//2)
    return g
def dlt(x):   # b = sum dlt_m G^(m)
    d = {m: arb(0) for m in BM}
    for j in range(0, J + 1): d[2*j + 1] += -xi0*x*Aeff*(xi0*x)**j/arb.fac_ui(j)
    for n, a in MODES.items(): d[n - 1] += -arb(n)/2*Aeff*a*x**(n//2)
    return d
# ---- per-mode Galerkin blocks (k-coords): Bc_m[i,p] = <G^m phi_i, lam_p^2 phi_p>, Bb_m[i,p] = <G^m phi_i', lam_p^2 phi_p> ----
def blk(m, shift):
    Mx = [[None]*N for _ in range(N)]
    for i, ni in enumerate(NS):
        q = AP[m]*AP[ni + shift]
        for p, np_ in enumerate(NS):
            Mx[i][p] = integ(q*AP[np_], arb(1)/2)/(nrm[ni]*nrm[np_])*lam[p]**2
    return Mx
def ratio(Mx):   # S = D^{-1} sym(B) D^{-1}, D = lam^{3/2}
    return [[(Mx[i][p] + Mx[p][i])/2/(lam[i]*lam[p])**(arb(3)/2) for p in range(N)] for i in range(N)]
SC = {m: ratio(blk(m, 0)) for m in CM}; SB = {m: ratio(blk(m, 1)) for m in BM}
print('337 | NTOP %d (N %d, lam* %s) | blocks built %.1fs' % (NTOP, N, lst.str(3), time.time() - t0)); sys.stdout.flush()
def frob(S): return sum((arb(abs(S[i][j]).upper())**2 for i in range(N) for j in range(N)), arb(0)).sqrt()
FC = {m: frob(SC[m]) for m in CM}; FB = {m: frob(SB[m]) for m in BM}
def ldl_pd(A):   # rigorous: True only if A is certified positive definite
    n = len(A); L = [[arb(0)]*n for _ in range(n)]; d = [arb(0)]*n
    for j in range(n):
        s = A[j][j] - sum((L[j][k]**2*d[k] for k in range(j)), arb(0))
        if not s > 0: return False
        d[j] = s
        for i in range(j + 1, n):
            L[i][j] = (A[i][j] - sum((L[i][k]*L[j][k]*d[k] for k in range(j)), arb(0)))/d[j]
    return True
def specbound(S):   # certified upper bound of max |eig| of symmetric arb S
    Sf = np.array([[float(S[i][j].mid()) for j in range(N)] for i in range(N)]); r = float(np.abs(np.linalg.eigvalsh(Sf)).max())
    mu = r*(1 + 1e-7) + 1e-12
    while True:
        m = arb(mu)
        if ldl_pd([[(m if i == j else 0) - S[i][j] for j in range(N)] for i in range(N)]) and \
           ldl_pd([[(m if i == j else 0) + S[i][j] for j in range(N)] for i in range(N)]): return m
        mu *= 1.001
def psdmax(G):   # certified upper bound of max eig of PSD arb G
    Gf = np.array([[float(G[i][j].mid()) for j in range(N)] for i in range(N)]); r = max(float(np.linalg.eigvalsh(Gf).max()), 0.0)
    mu = r*(1 + 1e-6) + 1e-14
    while True:
        m = arb(mu)
        if ldl_pd([[(m if i == j else 0) - G[i][j] for j in range(N)] for i in range(N)]): return m
        mu *= 1.01
comb = lambda co, Sd: [[sum((co[m]*Sd[m][i][j] for m in co), arb(0)) for j in range(N)] for i in range(N)]
# ---- cross term: per-mode functions (poly, Gaussian e^{-eta^2/2}) ----
Lq = lambda q: q.derivative().derivative() - arb(3)/2*eta*q.derivative() + eta*eta*q*arb(0.5)     # L(q e^{-eta^2/2}) / e^{-eta^2/2}
def Ffun(kind, m, ni):
    if kind == 'c':
        q = AP[m]*AP[ni]; return Lq(q)*(1/nrm[ni]), q*(arb((ni - 1)//2)**2/nrm[ni])           # L(c phi), P* L^2 phi = lam^2 c phi
    q = AP[m]*AP[ni + 1]; q2 = AP[m]*AP[ni]
    return Lq(q)*(1/nrm[ni]), (-q2.derivative() + eta*q2*arb(0.5))*(arb((ni - 1)//2)**2/nrm[ni])  # L(b phi'), P* f = -(b f)' - eta/2 b f
PROJ = [1] + NS
def crossdata(kind, ms):
    F = {m: [Ffun(kind, m, ni) for ni in NS] for m in ms}
    G = {}; Pr = {}
    for t in (0, 1):
        for m in ms:
            Pr[(t, m)] = [[integ(F[m][i][t]*AP[p], arb(1)/2)/nrm[p] for i in range(N)] for p in PROJ]
            for m2 in ms:
                if (t, m2, m) in G: G[(t, m, m2)] = [list(r) for r in zip(*G[(t, m2, m)])]; continue
                G[(t, m, m2)] = [[integ(F[m][i][t]*F[m2][j][t], arb(3)/4) for j in range(N)] for i in range(N)]
    return G, Pr
CD = {'c': crossdata('c', CM), 'b': crossdata('b', BM)}
print('  cross Gram built %.1fs' % (time.time() - t0)); sys.stdout.flush()
def alpha(kind, co):   # alpha with ||Pi_> L(Pu)||/sqrt(lam*) + ||Pi_> P*L^2 u||/lam*^{3/2} <= alpha sqrt(Q_u)
    G, Pr = CD[kind]; out = arb(0)
    for t, sc in ((0, lst.sqrt()), (1, lst**(arb(3)/2))):
        Gm = [[sum((co[m]*co[m2]*G[(t, m, m2)][i][j] for m in co for m2 in co), arb(0)) -
               sum((sum((co[m]*Pr[(t, m)][p][i] for m in co), arb(0))*sum((co[m]*Pr[(t, m)][p][j] for m in co), arb(0)) for p in range(len(PROJ))), arb(0))
               for j in range(N)] for i in range(N)]
        Gm = [[Gm[i][j]/(lam[i]*lam[j])**(arb(3)/2) for j in range(N)] for i in range(N)]
        out += psdmax(Gm).sqrt()/sc
    return out
def amode(kind, m): return alpha(kind, {m: arb(1)})
AMC = {m: alpha('c', {m: arb(1)}) for m in CM}; AMB = {m: alpha('b', {m: arb(1)}) for m in BM}
# ---- sup norms: |G^(m)| <= Gamma((m+1)/2)/sqrt(pi) (Fourier L1) ----
Sg = lambda m: arb(m + 1).__truediv__(2).gamma()/pi.sqrt()
def tau(kind, co):   # Q_v-coefficient (modes > N): sup-norm rows
    if kind == 'c':   # L(cv) = c w + p v + q v',  p = c''+eta c'/2 = -sum (m+1)/2 g_m G^m,  q = 2c'
        sc = sum((abs(co[m])*Sg(m) for m in co), arb(0)); sp_ = sum((abs(co[m])*(m + 1)/2*Sg(m) for m in co), arb(0))
        sq = 2*sum((abs(co[m])*Sg(m + 1) for m in co), arb(0))
        return sc/lst + sp_/lst**2 + sq*(lst + 1).sqrt()/lst**2
    s0 = sum((abs(co[m])*(2*Sg(m + 1) + arb(m)/4*Sg(m - 1)) for m in co), arb(0))     # 3b'/2 - eta b/4
    s1 = sum((abs(co[m])*(2*Sg(m + 2) + arb(m)/2*Sg(m)) for m in co), arb(0))          # b'' - b/2 - eta b'/2
    s2 = 2*sum((abs(co[m])*Sg(m + 1) for m in co), arb(0))                             # 2b'
    return s0/lst + s1*(lst + 1).sqrt()/lst**2 + s2/lst**2
def top(mu, al, ta):   # max eig of [[mu, al/2],[al/2, ta]] (inputs replaced by exact upper bounds)
    mu, al, ta = [arb(v.upper()) for v in (mu, al, ta)]
    return (mu + ta)/2 + (((mu - ta)/2)**2 + al*al/4).sqrt()
def dgam(x):
    g = {m: arb(0) for m in CM}
    for j in range(1, J + 1): g[2*j] += Aeff*xi0**j*x**(j - 1)/arb.fac_ui(j - 1)
    for n, a in MODES.items(): g[n] += Aeff*a*(n//2)*x**(n//2 - 1)
    return g
def ddlt(x):
    d = {m: arb(0) for m in BM}
    for j in range(0, J + 1): d[2*j + 1] += -Aeff*xi0**(j + 1)*(j + 1)*x**j/arb.fac_ui(j)
    for n, a in MODES.items(): d[n - 1] += -arb(n)/2*Aeff*a*(n//2)*x**(n//2 - 1)
    return d
# eta-cell enclosures of G^(m), m = 0..16, on [0, 20] (beyond 20: |G^(m)| <= |p_m| e^{-100}, booked by TAILG)
HE = 0.01; NE = 2000; GCELL = []
for i in range(NE):
    z = arb((i + 0.5)*HE, HE/2*1.000001); ez = (-z*z/4).exp()
    GCELL.append([AP[m](z)*ez for m in range(17)])
TAILG = [sum((abs(arb(P[m][k].numerator)/P[m][k].denominator)*arb(20)**k for k in range(len(P[m]))), arb(0))*(arb(-100)).exp() for m in range(17)]
def supf(cf):   # sup_eta |sum cf[m] G^(m)| (even/odd: half-line suffices)
    best = arb(0)
    for row in GCELL:
        v = abs(sum((cf[m]*row[m] for m in cf), arb(0)))
        if v.upper() > best.upper(): best = arb(v.upper())
    return best + sum((abs(cf[m])*TAILG[m] for m in cf), arb(0))
def addc(*pairs):
    out = {}
    for sc, d in pairs:
        for m, v in d.items(): out[m] = out.get(m, arb(0)) + sc*v
    return out
def tau(kind, co):   # Q_v-coefficient (modes > N): sup-norm rows of the combined coefficients
    if kind == 'c':   # L(cv) = c w + p v + q v',  p = c''+eta c'/2 = -sum (m+1)/2 g_m G^m,  q = 2c'
        sc = supf(co); sp_ = supf({m: -arb(m + 1)/2*v for m, v in co.items()}); sq = 2*supf({m + 1: v for m, v in co.items()})
        return sc/lst + sp_/lst**2 + sq*(lst + 1).sqrt()/lst**2
    s0 = supf(addc((2, {m + 1: v for m, v in co.items()}), (1, {m - 1: arb(m)/4*v for m, v in co.items()})))   # 3b'/2 - eta b/4
    s1 = supf(addc((2, {m + 2: v for m, v in co.items()}), (1, {m: arb(m)/2*v for m, v in co.items()})))       # b'' - b/2 - eta b'/2
    s2 = 2*supf({m + 1: v for m, v in co.items()})
    return s0/lst + s1*(lst + 1).sqrt()/lst**2 + s2/lst**2
# ---- remainder r_J of the h-expansion (all x in [0,1]): crude rigorous rows with lam >= 1 ----
xiJ = xi0**(J + 1)/arb.fac_ui(J + 1)
def remrow():
    # c-part: |B| <= sup|r| ||w||^2 + sup|r''+eta r'/2| ||k|| ||w|| + 2 sup|r'| ||k'|| ||w||, ||w||^2<=Q, ||k||<=||w||, ||k'||^2<=2||w||^2
    m = 2*J + 2; yG = lambda mm: 2*Sg(mm + 1) + mm*Sg(mm - 1)
    rc = Aeff*xiJ*(Sg(m) + Sg(m + 2) + yG(m + 1)/2 + 2*arb(2).sqrt()*Sg(m + 1))
    # b-part rb = -xi Aeff (h' tail): coefficient sups of order m+1 .. m+3 (L(bv') rows above with lam = 1)
    rb = xi0*Aeff*xiJ*(2*Sg(m + 2) + yG(m + 1)/4 + arb(2).sqrt()*(2*Sg(m + 3) + Sg(m + 1)/2 + yG(m + 2)/2) + 2*Sg(m + 2))
    return rc, rb
RC, RB = remrow()
print('  per-mode alpha built %.1fs | remainder rows c %s b %s' % (time.time() - t0, RC.str(3), RB.str(3))); sys.stdout.flush()
TMC = {m: tau('c', {m: arb(1)}) for m in CM}; TMB = {m: tau('b', {m: arb(1)}) for m in BM}
D2C = {m: arb(0) for m in CM}; D2B = {m: arb(0) for m in BM}
for j in range(2, J + 1): D2C[2*j] += Aeff*xi0**j/arb.fac_ui(j - 2)
for j in range(1, J + 1): D2B[2*j + 1] += Aeff*xi0**(j + 1)*(j + 1)*j/arb.fac_ui(j)
for n, a in MODES.items():
    D2C[n] += Aeff*a*(n//2)*(n//2 - 1); D2B[n - 1] += arb(n)/2*Aeff*a*(n//2)*(n//2 - 1)
# ---- cells in x = e^{-s} ----
res = {}
cells = []
for k in range(KC):
    xl, xh = arb(k)/KC, arb(k + 1)/KC; xc = (xl + xh)/2; xb = arb(xc.mid(), (xh - xl).mid()/2*1.000001)
    gc, gb = gam(xc), dlt(xc); dG, dD = dgam(xc), ddlt(xc); hw = (xh - xl)/2; h2 = hw*hw/2
    out = {}
    for kind, co, dco, Sd, Fd, Am, Tm, D2 in (('c', gc, dG, SC, FC, AMC, TMC, D2C), ('b', gb, dD, SB, FB, AMB, TMB, D2B)):
        # gamma(x) = gamma(xc) + (x-xc) gamma'(xc) + (x-xc)^2/2 gamma''(x~), |gamma_m''| <= D2[m] (one-signed coefficients, max at x = 1)
        mu = specbound(comb(co, Sd)) + hw*frob(comb(dco, Sd)) + h2*sum((D2[m]*Fd[m] for m in co), arb(0))   # Weyl
        al = alpha(kind, co) + hw*alpha(kind, dco) + h2*sum((D2[m]*Am[m] for m in co), arb(0))             # seminorm
        ta = tau(kind, co) + hw*tau(kind, dco) + h2*sum((D2[m]*Tm[m] for m in co), arb(0))
        if k in (0, KC - 1): print('    [%s] centre: mu %.5f alpha %.5f tau %.5f' % (kind, float(specbound(comb(co, Sd)).upper()), float(alpha(kind, co).upper()), float(tau(kind, co).upper())))
        out[kind] = (mu, al, ta, top(mu, al, ta) + (RC if kind == 'c' else RB))
    Lam = out['c'][3] + out['b'][3]
    cells.append((float(xl.mid()), float(xh.mid()), out, Lam))
    print('  x [%.3f,%.3f]: ck mu %.5f al %.4f tau %.4f -> %.5f | bk\' mu %.5f al %.4f tau %.4f -> %.5f | Lam <= %.5f  (%.0fs)'
          % (cells[-1][0], cells[-1][1], *[float(v.upper()) for v in out['c']], *[float(v.upper()) for v in out['b']], float(Lam.upper()), time.time() - t0))
    sys.stdout.flush()
grid = {}
for s in [0.0, 0.05, 0.0953, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]:
    xs = math.exp(-s); L = max(float(c[3].upper()) for c in cells if c[0] < xs - 1e-15)
    grid[repr(s)] = dict(Lam=L, Da3=L/math.sqrt(300), note='sup over s\' >= s (x-cells covering [0, e^-s])')
    print('  Lambda_bar(sup s\' >= %.4f) <= %.5f   e0*Lambda <= %.6f' % (s, L, L/math.sqrt(300)))
g = 0.9709; L0 = grid['0.0']['Lam']
print('gap of L_c (H): >= lam_min (1 - e0 Lam) = %.5f ; with certified r8c g %.4f: g_c >= %.5f [needs the H->w transfer]' % (1 - L0/math.sqrt(300), g, g*(1 - L0/math.sqrt(300))))
json.dump(dict(NTOP=NTOP, KC=KC, grid=grid, weight='H (e^{eta^2/4}); H->w transfer NOT included', certified='arb'),
          open(os.environ.get('OUT345L', os.path.join(HERE, 'lambda345_%d.json' % NTOP)), 'w'), indent=1)
print('total %.1fs' % (time.time() - t0))
