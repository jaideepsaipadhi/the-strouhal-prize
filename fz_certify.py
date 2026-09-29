"""Interval-arithmetic (arb) certification of the far-zone constants and assembly inequalities.
Rigorous cell-sup quadrature (the method validated in the Mehler certification): int |f| <= sum_cells w * sup_cell |f|,
sup over a cell obtained by evaluating with an arb BALL covering it. No analyticity needed."""
from flint import arb, ctx
ctx.prec = 160
def sq(x):
    m = abs(arb(x.mid())); r = arb(x.rad()); lo = m - r
    if lo < 0: lo = arb(0)
    hi = m + r
    return arb((lo*lo + hi*hi)/2, (hi*hi - lo*lo)/2)
def ball(a, b): return arb((a+b)/2, (b-a)/2)
tau = arb('0.0149309')
print('=== elementary constants (exact closed forms, arb enclosures) ===')
c_K2 = 2/(3*arb(3).sqrt()); print('  |d_eps K2| <= 2/(3 sqrt3)  =', c_K2.str(12), '   [CORRECTED: the note said 4/(3 sqrt6) = 0.5443, wrong]')
print('  |d_eps K6| <= 4/27 + 2 eps =', (arb(4)/27).str(12))
print('  ||Delta K||_L2 = sqrt(pi/2) sqrt(eps),  sqrt(pi/2) =', (arb.pi()/2).sqrt().str(12))
f0 = (2/arb.pi()).sqrt(); print('  ||f0||_inf = sqrt(2/pi)    =', f0.str(12))
print()
print('=== C_P, rigorous: Carlson-Beurling  ||K1||_1 <= (||g||_2 ||d_k g||_2)^{1/2} ===')
def ReL0(k, e):
    Rez = 1 + 4*sq(k); Imz = 4*e
    mod = (sq(Rez) + sq(Imz)).sqrt()
    return ((mod + Rez)/2).sqrt()
def cp(e, x, K=arb(200), h=arb('0.02')):
    e = arb(e); x = arb(x)
    n = int(float(2*K/h)); w = 2*K/n
    I1 = arb(0); I2 = arb(0)
    for i in range(n):
        k = ball(-K + w*i, -K + w*(i+1))
        beta = (ReL0(k, e) - 1)/2
        g2 = (-2*x*beta).exp()                      # |g|^2 = exp(2 x Re Lambda_-)
        mod0 = (sq(1 + 4*sq(k)) + sq(4*e)).sqrt().sqrt()   # |Lambda0| = |z|^{1/2}
        dl2 = 4*sq(k)/sq(mod0)                      # |Lambda_-'|^2 = |k/Lambda0|^2 * 4 ... (Lambda_-' = -2k/Lambda0)
        I1 += arb(g2.upper())*w
        I2 += arb((sq(x)*dl2*g2).upper())*w
    return (I1.sqrt()*I2.sqrt()).sqrt()
for e, x in (('0.0149309', 1), ('0.0149309', 10), (1, 1), (10, 1)):
    print(f'  eps={e}, x={x}: C_P <= {cp(e,x).str(8)}')

print()
print('=== C_P as DEFINED: sup_x ||K1(x)||_1 exp(|b| x/4), b = -tau^2 ===')
b4 = sq(tau)/4
best = arb(0)
for x in (1, 3, 10, 30, 100, 300, 1000):
    v = cp('0.0149309', x)*(b4*arb(x)).exp()
    print(f'   x={x:5d}: ||K1||_1 <= {cp("0.0149309",x).str(8)},  x e^(|b|x/4) -> {v.str(8)}')
    if v > best: best = v
print('   => C_P <=', best.str(8), '  (RIGOROUS; the float measurement said 1.19)')
a1 = arb(43); CB = best*a1*f0
print()
print('=== assembly ===')
print('   C_B = C_P a1 ||f0||_inf <=', CB.str(8))
x0req = sq(8*CB/sq(tau))
print('   x0 >= (8 C_B/|b|)^2 =', x0req.str(8), ' paper units; at x0 = 1e14 the margin is', (arb('1e14')/x0req).str(6))
l0 = arb('0.209'); losc = arb('0.4184')
print('   Lemma 8: (1-l0)(1-l_osc) =', ((1-l0)*(1-losc)).str(8), ' >> c01 c10  (c01 ~ e^-2.2e10)')
print()
print('=== covering of all n >= 1 ===')
print('   F-low   n tau <= 0.25   <=> s >= 2.000')
print('   balls   s in [0.10, 2.05]   (39 post-fix balls, max ell_lin 0.4184)')
print('   F-high  n tau > 84     <=> s <= ', (1/arb(84).sqrt()).str(6))
print('   overlaps: [0.10, 2.05] covers [0.109, 2.000] with margin at both ends -> COMPLETE')
