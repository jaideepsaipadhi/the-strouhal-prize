"""core_transp306.py -- arb constants for 306_CORE_TRANSPARENCY.md (python-flint, < 1 s).
No orbit input is used; every orbit-dependent factor is left symbolic in 306.
 (1) flux-class Oseen symbol bound  sup_xi |xi|^2/|i k Om + i xi_1 + nu|xi|^2| = 1/nu   (all k, all R)
 (2) log-Poincare constant on S2 for phi in V (phi = 0 at r = 1):  ||phi||_{L2(S2)} <= P2 ||grad phi||,
     P2^2 = int_{rho0}^{rho0'} r log r dr
 (3) reflection factors of a Dirichlet edge at R seen at rho_c (117-R, sharpened):
     potential m-mode (rho_c/R)^{2m};  m = 0 swirl (Stokes rigid mode) (rho_c^2-1)/(R^2-1);
     downstream edge -> interior: exp(-(lam + Re mu_k) D) <= exp(-2 lam D);
     upstream vortical: exp(-(Re mu_k - lam) D),  lam = 1/(2 nu), mu_k = sqrt(lam^2 + i k Om/nu),  D = R - rho_c
"""
from flint import arb, acb, ctx
ctx.prec = 128
Re = arb(65); nu = 2/Re; lam = 1/(2*nu)
Om = arb("0.4355")                       # Omega_lo (ledger v29); Re mu_k - lam increases with Om
print("nu = %s   1/nu (flux-class Oseen bound, PROVED, k- and R-uniform) = %s" % (nu, 1/nu))

def P2(r0, r1):
    r0, r1 = arb(r0), arb(r1)
    F = lambda r: r*r*(2*r.log()-1)/4      # antiderivative of r log r
    return (F(r1)-F(r0)).sqrt()
for (a, b) in [(20, 25), (20, 30), (20, 40)]:
    print("P2(S2=[%d,%d]) = %s" % (a, b, P2(a, b)))

print("\nreflection factors (rho_c, R):  pot m=1 | m=0 swirl | downstream exp(-2 lam D)")
for rc, R in [(40, 100), (100, 300), (40, 300), (200, 1000), (100, 1000)]:
    rc, R = arb(rc), arb(R); D = R-rc
    print("  (%s, %s): %s | %s | %s" % (rc.mid(), R.mid(), (rc/R)**2, (rc*rc-1)/(R*R-1), (-2*lam*D).exp()))

print("\nupstream vortical decay rate g_k = Re mu_k - lam  (per unit D); factor exp(-g_k D)")
for k in [0, 1, 2, 4, 16, 130, 287]:
    mu = (acb(lam*lam) + acb(0, 1)*k*Om/nu).sqrt()
    g = mu.real - lam
    print("  k=%4d  g_k = %s   exp(-g_k*60) = %s   exp(-g_k*200) = %s" % (k, g, (-g*60).exp(), (-g*200).exp()))
