# 21_BDRY_G3_CONSTS §3: COMPUTED-RIGOROUS certificate (python-flint arb) for the wall-layer multiplier
#   R_n(z) = z K_n(z)/K_{n-1}(z)  (K_{-1}=K_1),  z = s e^{i pi/4},  s >= S0 = 3.83  (s^2 = |k| Om / nu >= 0.4524*32.5).
# NO Bessel function is evaluated.  Ingredients (all proved in 21 §3):
#   (B) bootstrap from the Riccati ODE  s dg/ds = 2 z g + (g+p)(g+1/2-m),  g = R_n - z - p, p = n-1/2, m = n-1, g(inf)=0:
#       sup_{t>=s}|g| <= G_n(s) := smaller root of G^2 + (p+q-sqrt2 s)G + pq, q = |n-3/2|   (needs real roots).
#   (M) forward recurrence R_{n+1} = 2n + z^2/R_n, applied to DISCS (Moebius image of a disc is a disc).
#   (U) n >= 7: D(c_n,3) -> D(c_{n+1},3), c_n = p + sqrt(p^2+z^2) -- proved by hand (21 §3.3); here only a grid sanity check.
# Checked on every s-box of [S0, S1] (disc route) and analytically on [S1, inf) (bootstrap, monotone in s):
#   (a) |R_n - z| <= 2(n+1), n = 0..7;  (b) Re R_{n+1} >= n, n = 0..7 (=> |K_n(z r)/K_n(z)| <= 1, r >= 1);
#   (b') Re R_{n+1} - n >= (2/3) Re z, n = 0..6 (=> |K_n(z r)/K_n(z)| <= exp(-(2/3) Re z (r-1)));
#   (c) R_7 in D(c_7, 3) (hand-off to (U)).
# Usage: python3 g3_bessel_cert.py [nbox]   (default 2800 boxes, h = 0.02: ~30 s)
import sys, math
from flint import arb, acb, ctx
ctx.prec = 120
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 2800
S0, S1, NT = 3.83, 60.0, 7
sq2 = arb(2).sqrt(); e8 = acb(1, 1)/sq2
def G(n, s):   # bootstrap radius at s (arb, s exact lower end); returns None if no gap
    p = arb(n) - arb(1)/2; q = abs(arb(n) - arb(3)/2); b = sq2*s - p - q
    disc = b*b - 4*p*q
    if not (b > 0 and disc > 0): return None
    return (b - disc.sqrt())/2
def up(x): return x.upper() if isinstance(x, arb) else x
fails = 0; worst_a = [0.0]*(NT+1); worst_b = [1e9]*(NT+1); worst_c = 0.0; worst_eps = 0.0; worst_bp = 1e9
# Point discs at EXACT grid nodes s_i (no dependency blow-up), then the box [s_i, s_{i+1}] is covered by the
# a-priori ODE bound: s du/ds = u^2 - 2 m u - z^2 (m = n-1; valid for n = 0 with K_{-1} = K_1, m = -1).
# If |u(s_i) - c| <= r and eps satisfies h*Mx(eps)/s_i <= eps, Mx(eps) := sup_{|u-c|<=r+eps, s in box}|u^2-2mu-z^2|,
# then |u - c| <= r + eps on the box (u cannot leave the disc of radius r+eps before time h: speed <= Mx/s_i).
H = (S1 - S0)/NB
def point_discs(s):
    z = e8*s; z2 = acb(0, s*s)
    g1 = G(1, s)
    c, r = z + arb(1)/2, arb(g1.upper()); D = {1: (c, r)}
    for n in range(1, NT):
        m2 = c.real*c.real + c.imag*c.imag - r*r
        assert m2 > 0
        c = 2*n + z2*c.conjugate()/m2; r = abs(z2)*r/m2; D[n+1] = (c, r)
    c1, r1 = D[1]; m2 = c1.real**2 + c1.imag**2 - r1*r1
    D[0] = (z2*c1.conjugate()/m2, abs(z2)*r1/m2)
    return D
for i in range(NB):
    sa = arb(S0) + i*arb(H); sb = sa + arb(H); h = arb(H)
    D = point_discs(sa)
    sbox = arb.union(sa, sb); z = e8*sbox; z2 = acb(0, sbox*sbox)
    E = {}
    for n in range(0, NT+1):
        c, r = D[n]; m = n - 1
        eps = arb(0.05)
        for it in range(40):
            R = r + eps; Mx = abs(c*c - 2*m*c - z2) + (2*abs(c) + 2*abs(m) + R)*R
            if (h*Mx/sa < eps): break
            eps = 2*eps
        else:
            print("no eps", n, sa); fails += 1
        worst_eps = max(worst_eps, float(eps.upper()))
        E[n] = (c, r + eps)
    for n in range(0, NT+1):
        c, r = E[n]
        a = (abs(c - z) + r)/(n+1)                      # (a) sup |R_n - z|/(n+1)
        if not (a < 2): fails += 1; print("FAIL (a)", n, sa, a)
        worst_a[n] = max(worst_a[n], float(a.upper()))
    for n in range(0, NT):
        c, r = E[n+1]; b = c.real - r - n               # (b) Re R_{n+1} - n
        if not (b > 0): fails += 1; print("FAIL (b)", n, sa, b)
        worst_b[n] = min(worst_b[n], float(b.lower()))
        bb = b - (arb(2)/3)*sb/sq2                      # (b') Re R_{n+1} - n >= (2/3) Re z  (decay rate of K_n(z r))
        if not (bb > 0): fails += 1; print("FAIL (b')", n, sa, bb)
        worst_bp = min(worst_bp, float((b/(sb/sq2)).lower()))
    c, r = E[NT]; p = arb(NT) - arb(1)/2
    hh = abs(c - (p + (p*p + z2).sqrt())) + r            # (c)
    if not (hh < 3): fails += 1; print("FAIL (c)", sa, hh)
    worst_c = max(worst_c, float(hh.upper()))
print("  max ODE box inflation eps:", worst_eps)
print("disc route  s in [%.2f, %.0f], %d boxes (uniform): fails %d" % (S0, S1, NB, fails))
print("  max |R_n - z|/(n+1), n=0..7 :", ["%.4f" % w for w in worst_a])
print("  min Re R_{n+1} - n, n=0..6  :", ["%.4f" % w for w in worst_b[:NT]])
print("  min (Re R_{n+1} - n)/Re z, n=0..6 (>= 2/3 needed):", round(worst_bp, 4))
print("  max |R_7 - c_7| (<= 3)     : %.4f" % worst_c)
# tail s >= S1: bootstrap, every quantity monotone decreasing in s, so evaluate at S1
s = arb(S1); ok = True
for n in range(1, NT+1):
    g = G(n, s); p = arb(n) - arb(1)/2
    if g is None: ok = False; print("no gap at S1", n); continue
    a = (p + g)/(n+1); b = s/sq2 + p - g - (n-1)   # Re R_n - (n-1) >= s/sqrt2 + p - G_n
    ok &= bool(a < 2) and bool(b > (arb(2)/3)*s/sq2)
    if n == NT:
        h = g + p*p/(s*(2+sq2).sqrt()); ok &= bool(h < 3); print("  tail: |R_7-c_7| <=", h.upper())
g1 = G(1, s); r0 = s*(arb(1)/2 + g1)/(s - arb(1)/2 - g1)   # |R_0 - z| = s|R_1 - z|/|R_1|
ok &= bool(r0 < 2)
print("tail s >= %.0f (bootstrap): %s" % (S1, "OK" if ok else "FAIL"))
# (U) sanity grid (the proof is by hand, 21 §3.3): margin rho - |delta| - 3 s^2/(L(L-3)) with the proof's lower bounds
mn = 1e9
for n in range(7, 400, 3):
    p = n - 0.5
    for s in [S0*1.05**j for j in range(200)]:
        B = (p**4+s**4)**.25; A = ((p+1)**4+s**4)**.25; L = math.sqrt(p*p+B*B+math.sqrt(2)*p*B)
        d = (2*p+1)/math.sqrt(A*A+B*B+math.sqrt(2)*A*B)
        mn = min(mn, 3 - d - 3*s*s/(L*(L-3)))
print("(U) float sanity: min slack over grid n in [7,400), s in [3.83, 6e4]:", round(mn, 4))
# B_alpha
for al in ["0.75", "0.9"]:
    a = arb(al); B = (arb.pi()/2)**a/(1 - arb(2)**(arb(1)/2 - a)); print("B_%s in" % al, B)
print("ALL", "PASS" if (fails == 0 and ok) else "FAIL")
