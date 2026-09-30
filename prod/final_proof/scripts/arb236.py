# 236: rigorous (python-flint arb) redo of the beta=13 exponent audit of 228.
# Run: OMP_NUM_THREADS=1 python3 arb236.py     (seconds)
from flint import arb, ctx
ctx.prec = 200
nu = arb(2)/65; D = arb('1.3635'); R0 = arb(200); b = arb(13)
A = D/(4*arb.pi()*nu).sqrt(); Cmv = arb('8.465'); etac = arb('31.6'); a = etac/2
T = b*A*nu.sqrt()                          # transport coefficient (quadratic form, as in 228)
def d(eta, x=R0): s = nu*eta**2/x; return nu*eta**2/((1+s).sqrt()+1)   # = x(sqrt(1+s)-1), cancellation-free
def marg(eta, c, x=R0):
    s = nu*eta**2/x
    return b*(d(eta,x)*(1-2*nu*b)+nu)/(1+s).sqrt() - 1 - T*eta*(-eta**2/4).exp() - c
def Mf(m): return ((1-(-2*m).exp())/(2*m)).sqrt()/(1-(-m).exp())
def cof(dp):
    Ct = arb('1.931')*(1+arb(dp))+arb('0.02'); return arb('0.0707107')*(arb('1.931')+arb('2.007')+Ct)
def iv(lo, hi): return arb((arb(lo)+arb(hi))/2, (arb(hi)-arb(lo))/2)
def lower(x): return x.mid()-x.rad()
def upper(x): return x.mid()+x.rad()
def minmarg(eb, c, hi=60, tol=1e-7):
    # branch and bound: certified lower bound of min_{eta in [eb,hi]} marg; returns (lb, ub_seen)
    best_ub = marg(arb(eb), c); ubv = float(upper(best_ub)); stack = [(float(eb), float(hi))]; lb = 1e9; n = 0
    while stack:
        l, h = stack.pop(); n += 1
        v = marg(iv(l, h), c); vl = float(lower(v))
        vm = float(upper(marg(arb((l+h)/2), c))); ubv = min(ubv, vm)
        if vl >= ubv - tol or h - l < 1e-9: lb = min(lb, vl); continue
        m = (l+h)/2; stack += [(l, m), (m, h)]
    return lb, ubv, n
def tail_ok(c, h=60):   # eta >= h: marg >= b(1-2nu b)R0(1-1/sqrt(1+s)) - 1 - T h e^{-h^2/4} - c  (first part increasing in eta)
    s = nu*arb(h)**2/R0; return lower(b*(1-2*nu*b)*R0*(1-1/(1+s).sqrt()) - 1 - T*h*(-arb(h)**2/4).exp() - c)
print('A', A, ' T', T, ' 1-2nu b', 1-2*nu*b)
# (1)+(2): certified B at the 228 eta_b (and float re-optimisation on a grid, for choice only)
rows = [('1.78','6.065'),('2.51','6.26'),('3.82','6.61'),('10.3','8.125'),('25.7','10.94'),('33.4','12.115'),('64.1','16.015')]
Elist = {}
for dp, eb in rows:
    c = cof(dp); lb, ub, n = minmarg(eb, c); m = arb(lb)
    Bup = (arb('0.2')*arb(eb)**2).exp()*Cmv*Mf(m)
    # also the 212-quadratic eta_b and a local float re-opt
    print(f'dp {dp} c {float(c.mid()):.5f} eta_b {eb}: min margin in [{lb:.6f},{ub:.6f}] (boxes {n}), tail(eta>=60) >= {float(tail_ok(c)):.1f}; '
          f'Mf <= {float(upper(Mf(m))):.5f}; B <= {float(upper(Bup)):.5e}; lnB <= {float(upper(Bup.log())):.4f}')
    Elist[dp] = upper(Bup.log())
# where is min attained? derivative sign check at eta_b: min == value at eta_b iff lb ~ marg(eb)
# (3) skew kill: E(eta) = -2 b d(R0,eta) + etac^2/4 + a(eta-etac), eta>=etac.
# d'(eta) = nu*eta/sqrt(1+nu eta^2/R0) is increasing, so E' = -2b d' + a <= E'(etac) for all eta>=etac.
dprime = nu*etac/(1+nu*etac**2/R0).sqrt(); Ep = -2*b*dprime + a
E0 = -2*b*d(etac) + etac**2/4
print("E'(etac) =", Ep, '(<0 => E max at etac for ALL eta>=etac)')
print('Emax = E(etac) =', E0, ' asymptotic slope', -(2*b*(nu*R0).sqrt()-a))
thr_e13 = (-(E0) - b)/2; thr_rt2 = (-(E0) - b*arb(2).sqrt())/2
print('threshold lnB < ', thr_e13, '(cell e^13);', thr_rt2, '(cell e^{13 sqrt2})')
print('threshold using 199 value -133.9:', (arb('133.9')-b)/2, (arb('133.9')-b*arb(2).sqrt())/2)
for dp in Elist:
    ex1 = E0 + b + 2*Elist[dp]; ex2 = E0 + b*arb(2).sqrt() + 2*Elist[dp]
    exc = arb('-133.9') + b*arb(2).sqrt() + 2*Elist[dp]
    print(f' skew exponent dp {dp}: e13 <= {float(upper(ex1)):.3f}; e13rt2 <= {float(upper(ex2)):.3f}; (with -133.9, rt2) {float(upper(exc)):.3f}')
print('BX constant: E0 + 13 sqrt2 =', E0 + b*arb(2).sqrt(), ' (228: -115.5)')
# (4) off-wake
print('off-wake: a/sqrt(nu R0) =', a/(nu*R0).sqrt(), ' net', 2*b - a/(nu*R0).sqrt())
d01 = arb('0.1'); print('       eta_c re-chosen: sqrt(delta/2)/nu =', (d01/2).sqrt()/nu, ' net', 2*b - (d01/2).sqrt()/nu)
print('Oseen w0 off-wake rate 1/(2nu) =', 1/(2*nu), ' minus beta', 1/(2*nu)-b)
# source Gaussian: 0.25 eta^2 >= b d(x,eta) for all x>0: b d <= b nu eta^2/2 = 0.2 eta^2 (sqrt(1+u)-1<=u/2); gap coef
print('b nu/2 =', b*nu/2, ' Gaussian gap 0.25 - b nu/2 =', arb('0.25') - b*nu/2)
# T-a
g = b*nu/2; k = 2*g - arb('0.25')
for eb in ('6.25','6.26'):
    print('T-a coef eta_b', eb, ((arb.pi()/k).sqrt()*(k.sqrt()*arb(eb)).erfc()).sqrt())
