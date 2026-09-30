# a199_consts.py -- doc 199: Theorem-A constants at Re=65 (nu=2/65, D=1.3635). python-flint arb.
from flint import arb, ctx
ctx.prec = 120
pi = arb.pi(); nu = arb(2)/65; D = arb('1.3635'); R0 = arb(200); beta = arb(13)
# ---- item 1: C_mv (pure OU/heat constants; cutoff chi = cos^2 ramp on [3,6]) ----
kG = (8*pi)**arb(-0.25); kGp = (2*pi)**arb(0.25)/(4*pi.sqrt())
c1, c2 = pi/6, pi**2/18
duh = kG + kG*arb(4)/3*c2 + kGp*4*2*c1              # 0.447+0.326+0.936
# sharp sup (eta/2)|chi'| on [3,6] by interval subdivision (enclosure)
N = 6000; sh = arb(0)
for i in range(N):
    e = arb(3) + arb(3)*(arb(i) + arb(0.5)).__class__(arb(i)).union(arb(i+1))/N
    v = (e/2)*(pi/6)*abs((pi*(e-3)/3).sin())
    sh = sh if sh.upper() >= v.upper() else arb(v.upper())
crude = 3*c1
dr_c, dr_s = kG*arb(4)/3*crude, kG*arb(4)/3*sh
E125 = arb(1.25).exp()
print('Duhamel %s  drift crude %s (sup %s)  drift sharp %s (sup %s)' % (duh.str(6), dr_c.str(6), crude.str(6), dr_s.str(6), sh.str(6)))
Cmv_c = (duh+dr_c)*E125; Cmv_s = (duh+dr_s)*E125
print('C_mv crude %s  sharp %s ;  doc-198 formula (1.931+0.94)e^1.25 = %s' % (Cmv_c.str(6), Cmv_s.str(6), ((arb('1.931')+dr_c)*E125).str(5)))
# ---- item 3 ----
print('global-L2 factor (1-e^-1)^-1/2 =', ((1-(-arb(1)).exp())**arb(-0.5)).str(8))
# ---- item 4 ----
etac = arb('31.6'); a = etac/2; s = (nu*R0).sqrt()
print('off-wake: sqrt(nu R0)=%s  rate a/sqrt(nu R0)=%s (a=15.8 fixed) ; if eta_c re-chosen sqrt(2*0.1*R0/nu)=%s -> rate %s ; barrier^2 rate 2beta=%s'
      % (s.str(5), (a/s).str(5), ((arb('0.2')*R0/nu).sqrt()).str(5), ((arb('0.1')/2).sqrt()/nu).str(5), (2*beta).str(3)))
# skew exponent, exact d at x=R0 (worst x): E = -2 beta d + etac^2/4 + a(eta-etac) + 16
def E(e, x=R0): return -2*beta*x*((1+nu*e*e/x).sqrt()-1) + etac**2/4 + a*(e-etac) + 16
mx = None
for i in range(0, 20000):            # eta in [31.6, 31.6+2000], step 0.1 interval enclosure
    e = etac + arb(i).union(arb(i+1))/10
    v = E(e); mx = v.upper() if mx is None or v.upper() > mx else mx
print('max skew exponent over eta in [31.6, 2031.6] (exact d, x=R0, incl. log M^2=16): %.2f' % mx)
print('   E(31.6)=%s  E(57)=%s  E(80.6)=%s ; |y|=x at eta=%s' % (E(etac).str(4), E(arb(57)).str(4), E(arb('80.6')).str(4), ((R0/nu).sqrt()).str(4)))
# large eta: E ~ -(2 beta sqrt(nu R0) - a) eta
print('   asymptotic slope -(2 beta sqrt(nu R0) - a) =', (-(2*beta*s - a)).str(5))
# ---- item 5 ----
A = D/(4*pi*nu).sqrt(); cdt = beta*A*nu.sqrt()
c423 = arb('0.0707')*(arb('1.931') + arb('2.007') + arb('2.041'))
print('A=%s deficit coef beta A sqrt(nu)=%s ; M[f0]k1 coef=%s (R0^-1/2=%s)' % (A.str(6), cdt.str(6), c423.str(5), (1/R0.sqrt()).str(6)))
def mf(e, c=c423):
    m = arb('0.04')*e*e + arb('0.4') - 1 - cdt*e*(-e*e/4).exp() - c
    if m.lower() <= 0: return m, None
    return m, ((1-(-2*m).exp())/(2*m)).sqrt()/(1-(-m).exp())
best = None
for i in range(4800, 7001):
    e = arb(i)/1000; m, M = mf(e)
    if M is None: continue
    P = (arb('0.2')*e*e).exp()*M
    if best is None or P.upper() < best[2].upper(): best = (e, m, P, M)
e, m, P, M = best
print('argmin eta_b=%s  m=%s  Mfac=%s  e^{0.2eta^2} Mfac=%s' % (e.str(5), m.str(5), M.str(5), P.str(5)))
for ee in ['5.2', '5.3', '5.4', '5.48', '5.6', '6.0', '6.5']:
    x = arb(ee); m_, M_ = mf(x)
    print('  eta %s m %s Mfac %s prod*Cmv(sharp) %s' % (ee, m_.str(4), M_.str(4) if M_ is not None else '-', ((arb('0.2')*x*x).exp()*M_*Cmv_s).str(4) if M_ is not None else '-'))
print('b0 contribution at argmin: %s (C_mv sharp), %s (crude)' % ((P*Cmv_s).str(5), (P*Cmv_c).str(5)))
