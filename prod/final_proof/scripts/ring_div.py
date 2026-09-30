"""ring_div.py -- 176: divergence-form ring decay.  N u = div(Ubar(x)u + u(x)Ubar) (div u = div Ubar = 0), G := Ubar(x)u + u(x)Ubar,
G = 0 on the wall and outside r <= s.  For data g = div G supported in r <= s, the exterior Leray pressure mode
q_m = beta_m (r^-m + R2^-2m r^m) on r > s satisfies (Green with h_m = (r^m + r^-m) e^{-im th}, Neumann at r = 1):
   2 pi |W_m| |beta_m| = |int G : grad grad h_m| <= ||G|| ||Hess h_m||_{L2(1<r<s)},   W_m = r(h q' - q h') (constant).
Ring piece on S1 (as 174-A): ||T|| = |beta_m| N_m,  N_m^2 = 2 pi int_{S1} chi'^2 (q^2 + qt^2) r dr.
=> ||T|| <= A_div(s) ||G||,  A_div(s) = sup_m N_m ||Hess h_m|| / (2 pi |W_m|).
|Hess h|^2 = 4(|h_zz|^2 + |h_zbzb|^2) (h_{z zbar} = 0; cross terms average out for m != 0).  mpmath, exact quadrature."""
import mpmath as mp, sys
mp.mp.dps = 30
RCP, RC, R2 = mp.mpf(37), mp.mpf(50), mp.mpf(100); ell = mp.log(RC/RCP)
def Adiv(m, s):
    q = lambda r: r**(-m) + R2**(-2*m)*r**m; qt = lambda r: r**(-m) - R2**(-2*m)*r**m
    dq = lambda r: -m*r**(-m-1) + m*R2**(-2*m)*r**(m-1)
    h = lambda r: r**m + r**(-m); dh = lambda r: m*r**(m-1) - m*r**(-m-1)
    W = s*(h(s)*dq(s) - q(s)*dh(s))
    N2 = 2*mp.pi*mp.quad(lambda t: (6*t*(1-t)/ell)**2*(q(RCP*mp.e**(ell*t))**2 + qt(RCP*mp.e**(ell*t))**2)*ell, [0, 1])
    H2 = 2*mp.pi*4*mp.quad(lambda r: (m*m*(m-1)**2*r**(2*m-4) + m*m*(m+1)**2*r**(-2*m-4))*r, [1, 2, s])
    return mp.sqrt(N2*H2)/(2*mp.pi*abs(W))
for s in (34.7, 35.0, 90.0):
    vals = [(m, Adiv(m, mp.mpf(s))) for m in list(range(1, 80)) + [100, 150, 200]]
    mm, mx = max(vals, key=lambda t: t[1])
    print(f"s = {s}: sup_m A_div = {float(mx):.4e} at m = {mm};  m=1: {float(vals[0][1]):.4e}, m=2: {float(vals[1][1]):.4e}, m=200: {float(vals[-1][1]):.2e}")
# far data (supported in RF <= r <= R2, G = 0 at R2 since u = 0 there): pressure on (1, RF): q_m = g (r^m + r^-m);
# dual h = r^-m + R2^-2m r^m (Neumann at R2).  A_far = sup_m N'_m ||Hess h||_{L2(RF,R2)} / (2 pi |W|).
def Afar(m, RF):
    q = lambda r: r**m + r**(-m); dq = lambda r: m*r**(m-1) - m*r**(-m-1)
    qt = lambda r: r**m - r**(-m)
    h = lambda r: r**(-m) + R2**(-2*m)*r**m; dh = lambda r: -m*r**(-m-1) + m*R2**(-2*m)*r**(m-1)
    W = RF*(h(RF)*dq(RF) - q(RF)*dh(RF))
    N2 = 2*mp.pi*mp.quad(lambda t: (6*t*(1-t)/ell)**2*(q(RCP*mp.e**(ell*t))**2 + qt(RCP*mp.e**(ell*t))**2)*ell, [0, 1])
    H2 = 2*mp.pi*4*mp.quad(lambda r: (m*m*(m+1)**2*r**(-2*m-4) + m*m*(m-1)**2*R2**(-4*m)*r**(2*m-4))*r, [RF, R2])
    return mp.sqrt(N2*H2)/(2*mp.pi*abs(W))
for RF in (60.0, 90.0):
    vals = [(m, Afar(m, mp.mpf(RF))) for m in range(1, 80)]
    mm, mx = max(vals, key=lambda t: t[1]); print(f"far RF = {RF}: sup_m A_far = {float(mx):.4e} at m = {mm}")
