"""arb216_m0.py -- doc 216 item 2: RIGOROUS (python-flint arb/acb, point evaluations only) frozen-Stokes y_S(k) for the m = 0
free-flux (0F) mode, core layout (R = 100, rho_b = 34.7, S = [37, 50], log-smoothstep cut).
Setting (doc 216 sec 3.1): data f = psi_f' in L2((1,rho_b), s ds), int f ds = 0 (psi_f in H^1_0(1,rho_b), ||f|| = ||grad psi_f||);
u solves  L u := lam u - nu(u'' + u'/r - u/r^2) = f,  u(1) = u(R) = 0,  lam = i Om k,  kappa = sqrt(lam/nu),  x := Re kappa.
Exact rank-2 structure on S:  psi(r) = int_1^r u = beta + c(r) alpha,  u = -alpha y2(r)/C,
  beta = <f, ph>_{s ds},  ph(s) = (1/lam)(1/s - K1(kappa s)/K1(kappa))   (L ph = 1/s, ph(1) = 0),
  alpha = <f, y1>_{s ds}, y1 = I1(ks)K1(k) - K1(ks)I1(k), y2 = I1(kr)K1(kR) - K1(kr)I1(kR), C = nu r W[y1,y2] = -nu y1'(1) y2(1),
  c(r) = nu r (ph' y2 - ph y2')(r)/C   (c' = -y2/C).
Ring residual functional <s,v> = <v', F>_{L2(t dt)}, F = A(t)/t + b(t), A(t) = int_t^R a r dr, a = lam q + nu Lap(chi) w,
b = nu(q' + 2 chi' w), q = -2chi'u - Lap(chi) psi, w = -(u' + u/r);  ||s||_{H^-1}^2 = ||F||^2 - |int_1^R F dt|^2/ln R.
beta part (psi = 1, u = 0 on S): F2 = lam chi' - nu (Lap chi)' exactly (A2(t) = lam t chi'(t), A2(r1) = 0).
  ||T_beta||^2 = Gt * Mt,  Gt = int|ph|^2 s ds - |int ph ds|^2/ln rho_b  (CLOSED FORM: Lommel for int s K1(ks)K1(conj(k)s) ds),
  Mt = int_S |F2|^2 t dt - |int_S F2 dt|^2/ln R  (elementary; acb.integral).
alpha part: rigorous crude bound with |K_n(z)| <= K_n(Re z), |I_n(z)| <= e^{Re z} (integral representations), real K_n decreasing:
  ||T_alpha|| <= ||y1||_{L2(s ds)} * ||F_alpha||;  it is O(e^{-x (r1 - rho_b)}).
y_S(m=0,0F) in [||T_beta|| - ||T_alpha||, ||T_beta|| + ||T_alpha||].
usage: python3 arb216_m0.py k1 k2 ...     env PREC (default 320)"""
import sys, os, time
from flint import arb, acb, ctx
ctx.prec = int(os.environ.get('PREC', 320))
nu = arb(2)/65; Om = arb(4365431628)/10**10; R = arb(100); rb = arb(347)/10; r1 = arb(37); r2 = arb(50); L = (r2/r1).log()
I = lambda n, z: z.bessel_i(n); K = lambda n, z: z.bessel_k(n)

def chi(t):  # chi', chi'', Lap chi, (Lap chi)' of chi = 1 - (3tau^2 - 2tau^3), tau = ln(t/r1)/L (elementary: ball evaluation is fine)
    tau = (t/r1).log()/L; ph = -6*tau + 6*tau*tau; php = -6 + 12*tau
    c1 = ph/(L*t); lap = php/(L*L*t*t); dlap = 12/(L**3*t**3) - 2*php/(L*L*t**3); c2 = lap - c1/t
    return c1, c2, lap, dlap

def chisup(n=400):   # rigorous sup over S of |chi'|, |chi''|, |Lap chi|, |(Lap chi)'|
    out = [arb(0)]*4; h = (r2 - r1)/n
    for j in range(n):
        t = arb((r1 + (j + arb(1)/2)*h).mid(), (h/2).upper())
        for i, v in enumerate(chi(t)):
            u = abs(v).upper()
            if u > out[i]: out[i] = arb(u)
    return out

def integ(f, a, b, tol=40):
    return acb.integral(lambda z, an: f(z), acb(a), acb(b), rel_tol=arb(2)**-tol, eval_limit=10**6)

def ys(k):
    lam = acb(0, Om*k); kap = (lam/nu).sqrt(); kc = kap.conjugate(); x = kap.real
    # ---- beta part
    F2 = lambda t, lm: lm*chi(t)[0] - nu*chi(t)[3]
    M22 = integ(lambda t: F2(t, lam)*F2(t, lam.conjugate())*t, r1, r2).real
    iF2 = -lam - nu*(chi(acb(r2))[2] - chi(acb(r1))[2])
    Mt = M22 - (0 if os.environ.get('EDGE', 'D') == 'N' else abs(iF2)**2/R.log())   # doc 344: EDGE=N drops the mean (free outer edge)
    K1a = K(1, kap)
    def lommel(s):  # s (f'g - f g') / (kap^2 - kc^2), f = K1(kap s), g = K1(kc s)
        f, g = K(1, kap*s), K(1, kc*s)
        fp = kap*(-K(0, kap*s) - f/(kap*s)); gp = kc*(-K(0, kc*s) - g/(kc*s))
        return s*(fp*g - f*gp)/(kap*kap - kc*kc)
    iKK = (lommel(acb(rb)) - lommel(acb(1))).real                     # int_1^rb s |K1(kap s)|^2 ds
    iK = (-(K(0, kap*rb) - K(0, kap))/kap)                            # int_1^rb K1(kap s) ds
    G = (rb.log() - 2*(iK/K1a).real + iKK/abs(K1a)**2)/abs(lam)**2    # int |ph|^2 s ds
    hp = (rb.log() - iK/K1a)/lam                                      # int ph ds
    Gt = G - abs(hp)**2/rb.log()
    Tb = (Gt*Mt).sqrt()
    # ---- alpha part (crude rigorous)
    y1p1 = kap*((I(0, kap) - I(1, kap)/kap)*K1a + (K(0, kap) + K1a/kap)*I(1, kap))
    y2_1 = I(1, kap)*K(1, kap*R) - K1a*I(1, kap*R)
    C = -nu*y1p1*y2_1; aC = abs(C)
    K1R = arb(K(1, acb(x*R)).real); I1R = abs(I(1, kap*R))
    Kr1 = [arb(K(n, acb(x*r1)).real) for n in (0, 1)]                 # sup_S |K_n(kap r)| <= K_n(x r1)
    eI = (x*r2).exp()                                                 # sup_S |I_n(kap r)| <= e^{x r2}
    ak = abs(kap)
    A0 = (eI*K1R + Kr1[1]*I1R)/aC                                     # sup |y2|/|C|
    A1 = ak*(eI*(1 + 1/(ak*r1))*K1R + (Kr1[0] + Kr1[1]/(ak*r1))*I1R)/aC   # sup |y2'|/|C|
    aK1a = abs(K1a); al = abs(lam)
    P0 = (1/r1 + Kr1[1]/aK1a)/al; P1 = (1/(r1*r1) + ak*(Kr1[0] + Kr1[1]/(ak*r1))/aK1a)/al
    Psi = nu*r2*(P1*A0 + P0*A1)                                       # sup |c(r)|
    c1, c2, lp, dl = chisup()
    sa = al*(2*c1*A0 + lp*Psi) + nu*lp*(A1 + A0/r1)
    sb = nu*(2*c2*A0 + 2*c1*A1 + dl*Psi + lp*A0 + 2*c1*(A1 + A0/r1))
    supA = (r2 - r1)*r2*sa
    Fa = (supA*supA*r1.log()).sqrt() + ((r2*r2 - r1*r1)/2).sqrt()*(supA/r1 + sb)
    Ky1 = arb(K(1, acb(x)).real); aI1a = abs(I(1, kap))
    ny1 = (rb*rb/2).sqrt()*((x*rb).exp()*Ky1 + Ky1*aI1a)                  # ||y1||_{L2((1,rb), s ds)}
    Ta = ny1*Fa
    return Tb, Ta, Mt, Gt

if __name__ == '__main__':
    for k in sys.argv[1:]:
        t0 = time.time(); Tb, Ta, Mt, Gt = ys(arb(k))
        print(f"k={k:>8}  ||T_beta|| = {Tb.str(12, radius=True)}  ||T_alpha|| <= {Ta.upper().str(3)}"
              f"  => y_S(m=0,0F) <= {(Tb + Ta).upper().str(10)}  [{time.time()-t0:.1f}s]", flush=True)
