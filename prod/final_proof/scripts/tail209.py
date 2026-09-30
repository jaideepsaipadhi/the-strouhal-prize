"""209 item 3: analytic (closed-form, arb) majorants of the Lemma-P pinning constants a_m, beta_m for all |m| >= 2,
and the rigorous C_chi / Lambda_S bounds (item 2).  Pure closed forms evaluated in arb (python-flint): RIGOROUS.
usage: python3 tail209.py"""
import numpy as np
from flint import arb, acb
TP = 2*arb.pi()
def smooth_sup():   # smoothstep S=3t^2-2t^3: |S'|<=3/2, |S''|<=6
    return arb(3)/2, arb(6)
def pin_tail(m, S0, S1, R, d):
    """majorants (a_m^2 - 1, beta_m^2) for Lemma P at mode m>=2, layer width d; R=None -> exterior R=inf (no outer wall)"""
    m = arb(m); d = arb(d); S0 = arb(S0); S1 = arb(S1); s1, s2 = smooth_sup()
    corr = arb(1) if R is None else 1/(1 - arb(R)**(-2*m))
    # inner layer: z = K_in u_<(r), |K_in| <= kin (unit 2-D norm of g)
    kin = S0**(1-m)/(2*m*((TP*(2*m-2)).sqrt()))*corr
    up = (1+d)**m
    # u_<(1)=0 and |u_<'| <= 2m(1+d)^m on [1,1+d]  =>  |z| <= kin*2m*up*(r-1) <= kin*2m*up*d,  |z'| <= kin*2m*up
    z0 = kin*2*m*up*d; z1 = kin*2*m*up
    lap = 2*(s1/d)*z1 + z0*(s2/d**2 + s1/d)          # |Delta(phi z)| = |2 phi' z' + z(phi''+phi'/r)|, r>=1
    area = arb.pi()*((1+d)**2 - 1)
    Qi = lap**2*area
    Pi = ((s1/d*z0 + z1)**2 + m**2*z0**2)*area       # |grad((1-phi)z)|^2 <= e'^2 + m^2 e^2/r^2, r>=1
    Qo = Po = arb(0)
    if R is not None:
        R = arb(R)
        kout = S1**(m+1)/(((TP*(2*m+2)).sqrt()))/(2*m*R**m*(1 - R**(-2*m)))
        # on [R-d,R]: u_>(R)=0, |u_>'| <= (m/(R-d))((R/(R-d))^m + 1) =: w1  =>  |z| <= kout*w1*d, |z'| <= kout*w1
        w1 = m/(R-d)*((R/(R-d))**m + 1)
        y0 = kout*w1*d; y1 = kout*w1
        lapo = 2*(s1/d)*y1 + y0*(s2/d**2 + s1/(d*(R-d)))
        areao = arb.pi()*(R**2 - (R-d)**2)
        Qo = lapo**2*areao; Po = ((s1/d*y0 + y1)**2 + m**2*y0**2/(R-d)**2)*areao
    return Qi + Qo, Pi + Po
def cchi(S0, S1):
    """rigorous C_chi <= sqrt(c1^2 + c2^2), and Lambda_S (v(1)=0, any m), chi = smoothstep(log r) on [S0,S1]"""
    a, b = arb(S0), arb(S1); L = (b/a).log()
    lam2 = (b**2*(2*b.log()-1) - a**2*(2*a.log()-1))/4          # int_S r log r dr
    Lam = lam2.sqrt()
    s1, s2 = smooth_sup()
    c1sup = s1/(a*L); lapsup = s2/(a*L)**2
    # ||Delta chi||_S^2 = 2 pi int_0^1 36 (1-2t)^2 / (a^2 L^3) e^{-2Lt} dt  (exact integral, arb quadrature)
    I = acb.integral(lambda t, _: 36*(1-2*t)**2*acb.exp(-2*arb(L)*t), 0, 1).real
    nlap = (TP*I/(a**2*L**3)).sqrt()
    ln_ = (b**2*(2*(b/a).log()-1) + a**2)/4                        # int_S r log(r/a) dr
    c1 = nlap*(a.log()/TP).sqrt()                                   # |v(a)| <= ||grad v||_{r<a} sqrt(log a / 2pi)
    c2 = 2*c1sup + lapsup*ln_.sqrt()
    return dict(Lambda=Lam, chi1=c1sup, lapchi=lapsup, nlap=nlap, c1=c1, c2=c2, Cchi=(c1**2 + c2**2).sqrt(),
                Cchi_crude=2*c1sup + lapsup*Lam)
if __name__ == '__main__':
    for nm, S in (('core S1', (37, 50)), ('ext S2', (20, 24))):
        r = cchi(*S); print(nm, ' '.join(f"{k}={float(v.upper()):.6g}" for k, v in r.items()))
    import sys; sys.path.insert(0, __file__.rsplit('/', 1)[0]); from pin203b import pin_m
    DGRID = np.geomspace(1e-7, 3, 36)
    for nm, S0, S1, R in (('core', 37, 50, 100), ('ext R=1000', 20, 24, 1000), ('ext R=inf', 20, 24, None)):
        worst_a = worst_b = 0.0; rat = 0.0; m2 = []
        for d in DGRID:
            a0, b0 = pin_m(0, R if R else 1e3, (S0, S1), float(d))
            ta = max(float(pin_tail(m, S0, S1, R, float(d))[0].upper()) for m in (13,))
            tb = max(float(pin_tail(m, S0, S1, R, float(d))[1].upper()) for m in (13,))
            worst_a = max(worst_a, ta/(a0**2 - 1)); worst_b = max(worst_b, tb/b0**2)
            for m in range(13, 200):
                for i in (0, 1):
                    rat = max(rat, float((pin_tail(m+1, S0, S1, R, float(d))[i]/pin_tail(m, S0, S1, R, float(d))[i]).upper()))
            m2.append((float(d), float(pin_tail(2, S0, S1, R, float(d))[0].upper()), a0**2-1, float(pin_tail(2, S0, S1, R, float(d))[1].upper()), b0**2))
        print(f"{nm}: m=13 majorant / m=0 value, max over DGRID:  (a^2-1): {worst_a:.3e}   beta^2: {worst_b:.3e}   "
              f"ratio(m+1)/m max (13<=m<200): {rat:.4f}")
        print("   m=2 majorant vs m=0 (delta, a2^2-1, a0^2-1, b2^2, b0^2):", ' | '.join(f"{x[0]:.1e}:{x[1]:.2e},{x[2]:.2e},{x[3]:.2e},{x[4]:.2e}" for x in m2[::7]))
