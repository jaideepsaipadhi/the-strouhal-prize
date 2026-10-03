# 314 (3c)/(4): analytic (arb, python-flint) kernel constants for the level-3 data norm
#   N3(S) = sqrt(1+1/g) ||S'||_w + (||S||_w + ||2s S'||_{w,tail})/sqrt(g)        (304 identity (P); r8c weight, half line)
# applied to every eta-kernel that S is built from.  Pure analysis, no orbit input.
#  A. Biot-Savart back-map kernels (A_ROUND4 3.2: coupling = eps[-(eta G)''/2 Du + G'' Dv]):
#     K_u = (eta G)''/2, K_v = G''.   Linear (Schur) part: S = K D(eta, tau) with D in unweighted L^2_eta (Lemma S), so
#       ||K D||_w <= mu ||D||,  mu = sup|K| e^{eta^2/8}  (sqrt w <= e^{eta^2/8}, Lemma T3)
#       N3(K D) <= A_K ||D|| + B_K ||D'||,  A_K = sqrt(1+1/g) mu' + (mu + mu_t')/sqrt(g),  B_K = sqrt(1+1/g) mu + mu_t/sqrt(g)
#       mu' = sup|K'| e^{eta^2/8},  mu_t = sup_{eta>R} |2s K| e^{eta^2/8},  mu_t' = sup_{eta>R} |2s K'| e^{eta^2/8}.
#     Entrainment part (Du, Dv/eta independent of eta at leading order, A_ROUND4 3.4): S = K_ent a(tau) with K_ent in {(eta G)''/2, eta G''}
#       => N3(S)/||S||_w = N3(K_ent)/||K_ent||_w EXACTLY (analytic); the input functional (Gerf) is untouched by d_eta.
#     The O(eta sqrt(nu/x) log) correction of Du (A_ROUND4 l.961) uses K_log = eta(1 + log+(sqrt(R0/nu)/eta)) (eta G)''/2.
#  B. Gaussian-localised data S = c(eta) K(eta), K in {G, G', G'', G'''} (the T~/G-family slots of eps M f0):
#       N3(cK) <= sqrt(1+1/g)(sup|c'| ||K|| + sup|c| ||K'||) + (sup|c| ||K|| + sup|c| ||2sK'||_t + sup_t|eta c'|/2 ||K||_t)/sqrt(g)
#     per unit of the L^2_w budget sup|c| ||K||_w:   theta_K(r1, r2) = sqrt(1+1/g)(r1 + kK) + (1 + tK + r2 qK)/sqrt(g),
#     r1 = sup|c'|/sup|c|, r2 = sup_t|eta c'|/(2 sup|c|), kK = ||K'||/||K||, tK = ||2sK'||_t/||K||, qK = ||K||_t/||K||  (all printed).
# Run: OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 kern314.py   (~1 min) -> kern314.json
import os, sys, io, contextlib, types, json
from flint import arb, ctx
import sympy as sp
ctx.prec = 200
M = types.ModuleType('r8c'); M.__file__ = '/root/cyl/prod/re65/agrp_r8c_Dint.py'
src = open(M.__file__).read().replace('R0 = arb(200)', 'R0 = arb(_os.environ.get("R0V","300"))')
_argv = sys.argv; sys.argv = [sys.argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, M.__file__, 'exec'), M.__dict__)
sys.argv = _argv
ctx.prec = 200
o = M.config('0.98', 7, verbose=False)
g = arb(o['g'].lower()); R = o['R']; c_ = o['c']; nu = M.nu; R0 = M.R0
up = lambda x: float(arb(x.upper()).mid())
cw = (1 + 1/g).sqrt(); iw = 1/g.sqrt()
Fm = lambda t: ((t/2)*(t*t - 16*c_).sqrt() - 8*c_*(t + (t*t - 16*c_).sqrt()).log())/4
FR = Fm(R)
wex = lambda z: (2*(R*R/8 + (z*z - R*R)/8 - (Fm(z) - FR))).exp()
s_ = lambda z: (z*z/16 - c_).sqrt()
ETA_T = arb(60)
def cells(f, a, b, n):                 # rigorous enclosure of int_a^b f (interval cells)
    a, b = arb(a), arb(b); S = arb(0)
    for i in range(n):
        x0 = a + (b-a)*i/n; x1 = a + (b-a)*(i+1)/n
        S += f(arb(((x0+x1)/2).mid(), ((x1-x0)/2).mid()*1.000001 + 1e-30))*(x1 - x0)
    return arb(S.upper())
def supc(f, a, b, n):
    a, b = arb(a), arb(b); s = arb(0)
    for i in range(n):
        x0 = a + (b-a)*i/n; x1 = a + (b-a)*(i+1)/n
        v = abs(f(arb(((x0+x1)/2).mid(), ((x1-x0)/2).mid()*1.000001 + 1e-30)))
        if v.upper() > s.upper(): s = arb(v.upper())
    return s
# ---- kernels as  P(eta) e^{-eta^2/4} (sympy-exact P) ----
e = sp.symbols('eta', positive=True); Gs = sp.exp(-e**2/4)
def kern(expr):
    P = sp.expand(sp.simplify(expr/Gs)); dP = sp.expand(sp.simplify(sp.diff(expr, e)/Gs))
    return P, dP
def apoly(P):
    co = sp.Poly(P, e).all_coeffs()[::-1]
    cq = [sp.Rational(c) for c in co]
    return lambda z: sum((arb(c.p)/arb(c.q))*z**k for k, c in enumerate(cq))
def env_tail(P, b, extra_deg=0, extra_coef=1):
    """sup_{[60,inf)} |P(eta)| eta^extra_deg e^{-b eta^2} by Lemma T1 (monotone beyond 60)."""
    co = [abs(sp.Rational(c)) for c in sp.Poly(P, e).all_coeffs()[::-1]]
    T = ETA_T; tot = arb(0)
    for k, c in enumerate(co):
        if c == 0: continue
        d = k + extra_deg; assert T*T*2*b >= d
        tot += arb(c.p)/arb(c.q)*T**d*(-b*T*T).exp()
    return arb((tot*extra_coef).upper())
def tail_int(P, extra_deg=0, extra_coef=1):
    """int_T^inf (P eta^extra_deg)^2 e^{-eta^2/2} e^{eta^2/4} (w <= e^{eta^2/4}, Lemma T2 with beta = 1/4), T = R + 40."""
    T = R + 40; co = [abs(sp.Rational(c)) for c in sp.Poly(P, e).all_coeffs()[::-1]]
    # (sum |c_k| eta^{k+x})^2 <= (sum |c_k|)^2-weighted single-power bound: use (sum_k |c_k| T^{k-D}) eta^D with D = deg + x, valid for eta >= T >= 1
    D = len(co) - 1 + extra_deg; A = sum(arb(c.p)/arb(c.q)*T**(k + extra_deg - D) for k, c in enumerate(co))*extra_coef
    be = arb(1)/4; assert (2*be*T*T - 2*D) > 0
    return arb((A*A*T**(2*D)*(-be*T*T).exp()/(2*be*T - 2*D/T)).upper())
def wnorms(P, dP, nc=4000):
    p, dp = apoly(P), apoly(dP); G = lambda z: (-(z*z)/4).exp()
    core = cells(lambda z: (p(z)*G(z))**2*(z*z/4).exp(), 0, R, nc)
    tl = cells(lambda z: (p(z)*G(z))**2*wex(z), R, R + 40, nc) + tail_int(P)
    dcore = cells(lambda z: (dp(z)*G(z))**2*(z*z/4).exp(), 0, R, nc)
    dtl = cells(lambda z: (dp(z)*G(z))**2*wex(z), R, R + 40, nc) + tail_int(dP)
    stl = cells(lambda z: 4*s_(z)**2*(dp(z)*G(z))**2*wex(z), R, R + 40, nc) + tail_int(dP, 1, arb(1)/2)   # 4 s^2 <= eta^2/4
    return dict(K=(core + tl).sqrt(), Kt=tl.sqrt(), dK=(dcore + dtl).sqrt(), sdK=stl.sqrt())
def N3(nm):
    return cw*nm['dK'] + (nm['K'] + nm['sdK'])*iw
def supmv(Fexpr, a, b, n):
    """sup_{[a,b]} |F| for a sympy expression F(eta): mean-value cells |F| <= |F(mid)| + (h/2) sup_cell |F'| (arb)."""
    f = sp.lambdify(e, Fexpr, modules=[{'exp': lambda x: x.exp(), 'sqrt': lambda x: x.sqrt(), 'log': lambda x: x.log()}])
    df = sp.lambdify(e, sp.diff(Fexpr, e), modules=[{'exp': lambda x: x.exp(), 'sqrt': lambda x: x.sqrt(), 'log': lambda x: x.log()}])
    a, b = arb(a), arb(b); s = arb(0)
    for i in range(n):
        x0 = a + (b-a)*i/n; x1 = a + (b-a)*(i+1)/n; hm = ((x1-x0)/2).mid()
        xm = arb(((x0+x1)/2).mid()); ball = arb(xm.mid(), hm*1.000001 + 1e-30)
        v = abs(f(xm)) + abs(df(ball))*arb(hm)
        if v.upper() > s.upper(): s = arb(v.upper())
    return s
def musup(P, dP):
    G8 = sp.exp(-e**2/8); cc = sp.Rational(173, 100)
    assert abs(float((c_ - arb(173)/100).mid())) < 1e-15
    S2 = 2*sp.sqrt(e**2/16 - cc)
    mu = supmv(P*G8, 0, 60, 6000) + env_tail(P, arb(1)/8)
    mud = supmv(dP*G8, 0, 60, 6000) + env_tail(dP, arb(1)/8)
    mut = supmv(S2*P*G8, R, 60, 3000) + env_tail(P, arb(1)/8, 1, arb(1)/2)
    mutd = supmv(S2*dP*G8, R, 60, 3000) + env_tail(dP, arb(1)/8, 1, arb(1)/2)
    return dict(mu=mu, mud=mud, mut=mut, mutd=mutd)
out = {}
print('kern314: R0 %s | g %.6f R %s c %.4f | sqrt(1+1/g) %.6f, 1/sqrt(g) %.6f' % (os.environ.get('R0V'), up(g), R, up(c_), up(cw), up(iw)))
# ---- A. BS kernels, linear (Schur) part ----
for nm, ex in (('u', sp.diff(e*Gs, e, 2)/2), ('v', sp.diff(Gs, e, 2))):
    P, dP = kern(ex); m = musup(P, dP)
    A = cw*m['mud'] + (m['mu'] + m['mutd'])*iw; B = cw*m['mu'] + m['mut']*iw
    out['mu_' + nm] = {k: up(v) for k, v in m.items()}; out['mu_' + nm].update(A=up(A), B=up(B), A_over_mu=up(A/m['mu']))
    print('A.lin K_%s: mu %.8f  mu\' %.8f  mu_t %.3e  mu_t\' %.3e  =>  N3(K D) <= %.6f ||D|| + %.6f ||D\'||   (A/mu = %.5f)'
          % (nm, up(m['mu']), up(m['mud']), up(m['mut']), up(m['mutd']), up(A), up(B), up(A/m['mu'])))
assert abs(out['mu_v']['mu'] - 2*float(arb(-1.25).exp().mid())) < 1e-4 and abs(out['mu_u']['mu'] - 0.67782060) < 1e-4, 'mu check vs 206'
# ---- A. entrainment kernels: exact N3 ratio ----
for nm, ex in (('(etaG)\'\'/2', sp.diff(e*Gs, e, 2)/2), ('eta G\'\'', e*sp.diff(Gs, e, 2))):
    P, dP = kern(ex); wn = wnorms(P, dP); th = N3(wn)/wn['K']
    out['ent_' + nm] = dict(K=up(wn['K']), dK=up(wn['dK']), sdK=up(wn['sdK']), N3=up(N3(wn)), theta=up(th))
    print('A.ent %-12s ||K||_w %.6f ||K\'||_w %.6f ||2sK\'||_t %.3e  N3(K) %.6f  theta = N3/||K|| = %.5f' % (nm, up(wn['K']), up(wn['dK']), up(wn['sdK']), up(N3(wn)), up(th)))
# log-corrected Du kernel (A_ROUND4 l.961): K_log = eta(1 + log+(L/eta)) (eta G)''/2, L = sqrt(R0/nu) > 60 so log+ = log(L/eta) on (0, 60]
Lb = (R0/nu).sqrt(); Pu, dPu = kern(sp.diff(e*Gs, e, 2)/2); pu, dpu = apoly(Pu), apoly(dPu)
G = lambda z: (-(z*z)/4).exp()
Kl = lambda z: z*(1 + (Lb/z).log())*pu(z)*G(z)
dKl = lambda z: ((1 + (Lb/z).log()) - 1)*pu(z)*G(z) + z*(1 + (Lb/z).log())*dpu(z)*G(z)
eps_ = arb('1e-6')      # [0, 1e-6]: |K_log| <= 1e-6 (1 + log(L/1e-6)) sup|pu| -> negligible, enclosed below
k0 = cells(lambda z: Kl(z)**2*(z*z/4).exp(), eps_, R, 6000) + eps_*(eps_*(1 + (Lb/eps_).log())*2)**2
d0 = cells(lambda z: dKl(z)**2*(z*z/4).exp(), eps_, R, 6000) + eps_*((1 + (Lb/eps_).log())*2)**2
kt = cells(lambda z: Kl(z)**2*wex(z), R, 60, 4000); dt = cells(lambda z: dKl(z)**2*wex(z), R, 60, 4000)
st = cells(lambda z: 4*s_(z)**2*dKl(z)**2*wex(z), R, 60, 4000)
# beyond 60: |log factor| <= 1 + log(L/60) <= 1.5 (L = 98.7 at R0 300, nu 2/65; asserted below); and for eta >= L log+ = 0
assert (1 + (Lb/60).log()) < 1.6
kt += tail_int(Pu, 1, arb('1.6')); dt += 2*(tail_int(dPu, 1, arb('1.6')) + tail_int(Pu, 0, arb('1.6'))); st += 2*(tail_int(dPu, 2, arb('0.8')) + tail_int(Pu, 1, arb('0.8')))   # (a+b)^2 <= 2a^2 + 2b^2
wl = dict(K=(k0 + kt).sqrt(), dK=(d0 + dt).sqrt(), sdK=st.sqrt())
out['ent_log'] = dict(K=up(wl['K']), dK=up(wl['dK']), N3=up(N3(wl)), theta=up(N3(wl)/wl['K']))
print('A.ent K_log       ||K||_w %.4f (A_ROUND4 H-norm 23.16) ||K\'||_w %.4f  N3 %.4f  theta %.5f' % (up(wl['K']), up(wl['dK']), up(N3(wl)), up(N3(wl)/wl['K'])))
# ---- B. Gaussian-family data kernels ----
for j in range(4):
    P, dP = kern(sp.diff(Gs, e, j)); wn = wnorms(P, dP)
    kK = wn['dK']/wn['K']; tK = wn['sdK']/wn['K']; qK = wn['Kt']/wn['K']
    out['G%d' % j] = dict(K=up(wn['K']), kK=up(kK), tK=up(tK), qK=up(qK), theta0=up(cw*kK + (1 + tK)*iw))
    print('B. G^(%d): ||K||_w %.6f  kK %.5f tK %.3e qK %.3e  => theta_K(r1, r2) = %.5f (r1 + %.5f) + (%.5f + %.3e r2)'
          % (j, up(wn['K']), up(kK), up(tK), up(qK), up(cw), up(kK), up((1 + tK)*iw), up(qK*iw)))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'kern314.json'), 'w'), indent=1)
print('wrote kern314.json')
