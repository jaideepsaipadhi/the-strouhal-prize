"""ring_decay.py -- 174 (route a): sharp mode-wise bound for the potential part of the core->ring commutator on S1.
On r > rho_b, (I-P)f = grad q_f with q_f,m = beta (r^-m + R^-2m r^m) (Neumann at R2 since f = 0 there), and on S1
lambda u = -grad q_f - P M u, so lambda psi = -qt_f (harmonic conjugate, qt_m = beta (r^-m - R^-2m r^m)) + psi[PMu].
Potential part of a_k: T f := lambda psi_f grad^perp chi1 - q_f grad chi1 on S1 (119's psi + q_f pieces), |.| <= |chi1'|(|qt| + |q|).
Bound: ||T f|| <= A_m ||grad q_f||_{r>rho_b} <= A_m ||(I-P) f|| <= A_m ||f||,
  A_m^2 = int_{S1} chi'^2 (q^2+qt^2) r dr / int_{rho_b}^{R} (q'^2 + m^2 q^2/r^2) r dr   (theta-averages cancel).
chi1 = smoothstep 3t^2-2t^3 in t = ln(r/rho_c')/ell, so r chi' = s'(t)/ell.  m = 0: q const on r > rho_b (gauge 0), no term.
Exact (mpmath quad).  Also 116's crude floor sqrt2 (1.5/l) (rho_b/rho_c')^{m} and 119-U's (1.5/l)(1 + e^-gap) for comparison."""
import mpmath as mp, sys
mp.mp.dps = 30
RB, RCP, RC, R2 = [mp.mpf(x) for x in (sys.argv[1:5] if len(sys.argv) > 4 else (34.7, 37, 50, 100))]
ell = mp.log(RC/RCP)
def A(m):
    q = lambda r: r**(-m) + R2**(-2*m)*r**m
    qt = lambda r: r**(-m) - R2**(-2*m)*r**m
    dq = lambda r: -m*r**(-m-1) + m*R2**(-2*m)*r**(m-1)
    num = mp.quad(lambda t: (6*t*(1-t)/ell)**2*(q(RCP*mp.e**(ell*t))**2 + qt(RCP*mp.e**(ell*t))**2)*ell, [0, 1])  # r dr * (chi')^2 = (s'/ell)^2 dr/r = (s'/ell)^2 ell dt
    den = mp.quad(lambda r: (dq(r)**2 + m*m*q(r)**2/r**2)*r, [RB, RC, R2])
    return mp.sqrt(num/den)
print(f"layout rho_b={RB} S1=[{RCP},{RC}] R2={R2}: ell={float(ell):.4f}, (1.5/l)={float(1.5/ell):.3f}")
best = 0
for m in (1, 2, 3, 4, 6, 10, 20, 50):
    a = A(m); best = max(best, a)
    print(f"  m={m:3d}  A_m = {float(a):.4f}   116 crude sqrt2(1.5/l)(rho_b/rho_c')^m = {float(mp.sqrt(2)*1.5/ell*(RB/RCP)**m):.4f}")
print(f"  sup_m A_m = {float(best):.4f}   (119-U potential limit (1.5/l)(1 + e^-gap) = {float(1.5/ell*(1 + RB/RCP)):.3f})")
# all modes 1..200 (monotonicity check) + tail majorant m > 200:
#   num <= (2.25/ell^2) * ell * 2 rho_c'^{-2m} (1 + (rho_c rho_c'/R2^2)^{2m})... <= (4.5/ell) rho_c'^{-2m} * 2 ;  den >= m (rho_b^{-2m} - R2^{-2m}) / 1  (the r^-m energy on (rho_b,R2), cross term >= 0 dropped conservatively? use half)
vals = [A(m) for m in range(1, 201)]
print(f"  all m=1..200: max A_m = {float(max(vals)):.4f} at m = {1 + vals.index(max(vals))}; monotone decreasing: {all(vals[i] >= vals[i+1] for i in range(199))}")
m = 201; maj = mp.sqrt((9/ell)*RCP**(-2*m)/((m/2)*(RB**(-2*m) - R2**(-2*m))))
print(f"  tail majorant m>200: A_m <= {float(maj):.2e}")
