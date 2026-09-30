"""214: Lemma P uniformly in delta (items 1-2) and the exterior trace-bound T1 (item 3).
Items 1-2 are RIGOROUS (python-flint arb; acb.integral for the 1-D smoothstep integrals; monotone-in-delta enclosures on a
subinterval cover of (0, D0]).  Item 3 numbers (last block) are float, same label as g3_209.
usage: python3 lemmap214.py [D0=0.1]"""
import sys, numpy as np
from flint import arb, acb
TP = 2*arb.pi(); PI = arb.pi()
D0 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1
s1, s2 = arb(3)/2, arb(6)                                  # sup|S'|, sup|S''| of S = 3t^2 - 2t^3

def integ(f):                                              # rigorous integral over [0,1] of a real-analytic integrand
    return acb.integral(lambda t, _: f(t), 0, 1).real
# m = 0 pieces (s = (r-1)/delta, r = 1 + delta s):  delta(a0^2-1)/(2 pi kappa) = d/(1+d)^2 + T1 - 2 T2 + 2 T3
S  = lambda t: 3*t**2 - 2*t**3
Sp = lambda t: 6*t*(1 - t)
def T1(d): return integ(lambda t: Sp(t)**2/(1 + arb(d)*t))                    # decreasing in d; T1(0) = 6/5
def T2(d): return arb(d)*integ(lambda t: S(t)*Sp(t)/(1 + arb(d)*t)**2)       # increasing for d < 1; T2(0) = 0
def T3(d): return arb(d)**2*integ(lambda t: S(t)**2/(1 + arb(d)*t)**3)       # increasing for d < 2; T3(0) = 0
def P0(d): return integ(lambda t: (1 - S(t))**2/(1 + arb(d)*t))              # beta0^2/(2 pi kappa delta), decreasing; P0(0)=13/35
def Tz(d, f): return (arb(6)/5 if d == 0 else f(d))

def m0_encl(da, db, kap):
    """on delta in [da, db]: bounds for delta(a0^2-1), beta0^2/delta (upper and lower)"""
    hi = (arb(db)/(1+arb(db))**2 if db < 1 else arb(1)/4) + (arb(6)/5 if da == 0 else T1(da)) - 2*(0 if da == 0 else T2(da)) + 2*T3(db)
    lo = (min(arb(da)/(1+arb(da))**2, arb(db)/(1+arb(db))**2)) + T1(db) - 2*T2(db) + (0 if da == 0 else 2*T3(da))
    bhi = (arb(13)/35 if da == 0 else P0(da)); blo = P0(db)
    return TP*kap*hi, TP*kap*lo, TP*kap*bhi, TP*kap*blo

def maj(m, d, S0, S1, R, tail):
    """sup over delta' <= d of  delta'(a_m^2-1)  and of  beta_m^2/delta'  (majorant, monotone form); R=None: R = inf.
    tail=True: the 209 closed forms (valid, decreasing in m for m >= 13); False: finite-S Cauchy-Schwarz (valid m >= 1)."""
    m = arb(m); d = arb(d); S0 = arb(S0); S1 = arb(S1)
    corr = arb(1) if R is None else 1/(1 - arb(R)**(-2*m))
    if tail:
        kin = S0**(1-m)/(2*m*((TP*(2*m-2)).sqrt()))*corr
    else:
        Iin = ((S1/S0).log() if m == 1 else (S0**(2-2*m) - S1**(2-2*m))/(2*m-2))           # int_S s^{1-2m} ds
        kin = (Iin/TP).sqrt()/(2*m)*corr                                                       # |u_>| <= (R/s)^m, |C| = 2m R^m (1-R^-2m)
    z1 = kin*2*m*(1+d)**m
    dQ = z1**2*(2*s1 + s2 + s1*d)**2*PI*(2 + d)
    Pd = z1**2*((s1 + 1)**2 + m**2*d**2)*PI*(2 + d)
    if R is not None:
        R = arb(R)
        if tail: kout = S1**(m+1)/((TP*(2*m+2)).sqrt())/(2*m*R**m*(1 - R**(-2*m)))
        else:    kout = (((S1**(2*m+2) - S0**(2*m+2))/(2*m+2))/TP).sqrt()/(2*m*R**m*(1 - R**(-2*m)))
        w1 = m/(R-d)*((R/(R-d))**m + 1); y1 = kout*w1
        dQ += y1**2*(2*s1 + s2 + s1*d/(R-d))**2*TP*R
        Pd += y1**2*((s1 + 1)**2 + m**2*d**2/(R-d)**2)*TP*R
    return dQ, Pd

def cover(D0):
    e = [0.0] + list(np.geomspace(1e-9, D0, 120)); return list(zip(e[:-1], e[1:]))

for nm, S0, S1, R in (('core S1=[37,50], R=100', 37, 50, 100), ('ext S2=[20,24], inner wall, R=inf', 20, 24, None)):
    kap = (arb(S1)**2 - arb(S0)**2)/(4*PI)
    al2 = ga = bh = arb(0); worst13 = [0, 0]; worst_small = {}; lim = TP*kap*arb(6)/5
    for da, db in cover(D0):
        ahi, alo, bhi, blo = m0_encl(da, db, kap)
        al2 = max(al2, (arb(db) + ahi).upper()); bh = max(bh, bhi.upper())
        ga = max(ga, (bhi.sqrt()*2*arb(2).sqrt()/PI*(1 + arb(db)).sqrt()).upper())
        q13, p13 = maj(13, db, S0, S1, R, True)
        worst13[0] = max(worst13[0], float((q13/alo).upper())); worst13[1] = max(worst13[1], float((p13/blo).upper()))
        for m in range(1, 13):
            q, p = maj(m, db, S0, S1, R, False)
            w = worst_small.setdefault(m, [0, 0]); w[0] = max(w[0], float((q/alo).upper())); w[1] = max(w[1], float((p/blo).upper()))
    # decay in m (209 forms), uniform in delta <= 3: inner ratio <= ((1+d)/S0)^2 (14/13)^2, outer <= (S1/(R-d) 14/13)^2 (14/13)^2
    rin = ((1 + arb(3))/S0)**2*(arb(14)/13)**2
    rout = arb(0) if R is None else (arb(S1)/(arb(R) - 3)*arb(14)/13)**2*(arb(14)/13)**2
    print(f"== {nm}, delta in (0, {D0}] ==")
    print(f"  lim delta a0^2 = 0.6(S1^2-S0^2) = {float(lim.mid()):.6f};  alpha = sup sqrt(delta) a0 <= {float(al2.sqrt().upper()):.6f}")
    print(f"  bhat = sup beta0/sqrt(delta) <= {float(bh.sqrt().upper()):.6f}  (limit sqrt((S1^2-S0^2)/2 * 13/35))")
    print(f"  gamma = sup beta0 ell/delta^1.5 <= {float(ga):.6f}")
    print(f"  m>=13 majorant / m=0 lower bound, sup over delta: (a^2-1) {worst13[0]:.3e}  beta^2 {worst13[1]:.3e};  "
          f"(m+1)/m ratio <= {float(max(rin, rout).upper()):.4f}")
    print("  m=1..12 finite-S majorant / m=0 (a, beta):", ' '.join(f"{m}:{w[0]:.2e},{w[1]:.2e}" for m, w in worst_small.items()))

# ---- item 3: exterior T1 with the trace bound (float, g3_209 constants for ext) ----
print("\n== item 3: exterior (whole-plane X), T1 with the trace bound, per unit B, W2 (mu = 0) ==")
nu = 2/65; J = 16; Om = 0.4355
Uinf, gf, gsym, L1, L1p = 1.3895, 8.2634, 4.1304, 1.7767, 3.194
CXw, CX0 = None, 4.1300
al_e, bh_e = 10.2860, 5.7174
def steps(K):
    th = lambda s: s*(1 + J/K)**(s + 1); Omp = Om - gf/K
    aa = Uinf/np.sqrt(K); c1 = th(0.5)*L1/K**1.5; c2 = (gsym + th(0.5)*L1p/K)/K
    f = lambda Y: nu*Y*Y - (lambda T: T + c1*T*Y + c2*T*T)((1 + aa*Y)/Omp)
    lo, hi = 0.0, 1.0
    while f(hi) < 0: hi *= 2
    for _ in range(200):
        mid = (lo+hi)/2; lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    Y = hi; T = (1 + aa*Y)/Omp; U1 = Uinf + th(1.0)*L1/K; b1 = T + 1/Om
    P = 2*U1*K**-0.75*(b1 + 1/Om); Q = nu*K**-0.5*b1/Om; X = (P + np.sqrt(P*P + 4*Om*Q))/(2*Om)
    return T, Y, X
for K in [120, 240, 960, 7680, 122880, 1e6, 1e7]:
    T, Y, X = steps(K)
    best = min((Om*al_e*K**-0.25*d0**-0.5*X + Om*bh_e*np.sqrt(2)*d0*K**0.25*np.sqrt(T*Y), d0) for d0 in np.geomspace(1e-6, 0.1, 400))
    old = min((Om*al_e*K**-0.25*d0**-0.5*X + Om*5.34*d0**1.5*K**0.5*Y, d0) for d0 in np.geomspace(1e-6, 0.1, 400))
    print(f"  K={K:>9g}  T1/C_chi: trace {best[0]:.4g} (d0={best[1]:.2e})   203-wall form {old[0]:.4g}   ratio {best[0]/old[0]:.3f}")
