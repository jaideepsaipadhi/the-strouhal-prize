# 300 item 6: boundary trace at |eta| = eta_b by weighted Agmon (fixed tau) instead of the
# heat-Duhamel mean-value lemma. python-flint arb.  Run: python3 agmon300.py
from flint import arb, ctx
ctx.prec = 120
pi = arb.pi()
# --- C_mv(L) exactly as scratch_scripts/a248/cmv248.py (+ 255 kappa_d drift variant) ---
kG = (8*pi)**arb(-0.25); kGp = (2*pi)**arb(0.25)/(4*pi.sqrt())
duh = kG + kG*arb(4)/3*(pi**2/18) + kGp*8*(pi/6); E125 = arb(1.25).exp()
def supdr(L, kd=0, N=3000):
    s = arb(0); L = arb(L)
    for i in range(N):
        e = L + arb(3)*arb(i).union(arb(i+1))/N
        v = (e/2 + arb(kd))*(pi/6)*abs((pi*(e-L)/3).sin())
        if v.upper() > s.upper(): s = arb(v.upper())
    return s
def cmv(L, kd=0): return (duh + kG*arb(4)/3*supdr(L, kd))*E125
# --- A-norm sup constants, folded chain, R0 300, D 1.47, tail-corrected (scripts/a297/run297.log, variant AT) ---
n0 = arb('4.2923'); n1 = arb('6.5687')
# --- R0 300 epsilon_f, all-f0 row E (297 3.2) for the withdrawn frozen-kappa factor ---
ef = arb('0.2004')
print('Duhamel 1.70854 check:', duh.str(8))
print('%6s %10s %10s %12s %12s %12s %10s' % ('eta_b', 'C_mv', "C_mv'(kd.1017)", 'frozen x', 'C_ag', 'C_ag/C_mv', 'dlnB'))
for eb in ['4.85', '4.855', '4.9', '4.92', '5.58', '6.0']:
    e = arb(eb)
    c = cmv(e); cp = cmv(e, '0.1017'); cf = cp*(1+ef)/(1-ef)
    cag = (-(e*e)/8).exp()*(n1/n0).sqrt()       # |phi(eta_b)| <= e^{-eta_b^2/8} sqrt(n0 n1) D  =  C_ag * (n0 D)
    print('%6s %10.5f %10.5f %12.5f %12.6f %12.6f %10.4f' % (eb, float(c.upper()), float(cp.upper()), float(cf.upper()),
          float(cag.upper()), float((cag/c).upper()), float((cag/cp).log().upper())))
# admissible n1/n0 for C_ag <= C_mv at eta_b = 4.85 (robustness of the replacement)
e = arb('4.85'); print('C_ag <= C_mv(4.85) iff n1/n0 <=', ((cmv(e)*(e*e/8).exp())**2).str(6))
# Z1 budget (unchanged: Z1_(b') = 0), threshold 0.6430 (297, folded, b 294)
for K in ['1', '1.1', '1.25']:
    for eta in ['0', '0.1']:
        print('K_tr', K, 'eta', eta, 'Z1_max =', (1 - (arb('0.6430')*arb(K)/(1-arb(eta))).sqrt()).str(5))
