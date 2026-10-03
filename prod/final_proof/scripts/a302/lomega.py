# 302: constants for the Omega-class Hdot^1 cost (item 3 bookkeeping).  python-flint arb, 80 bits.
# Layout (260/276): rho0=20, rho0'=24, rho_a=28.9, rho_b=34.7, rho_c'=37, rho_c=50; C^2 quintic ramp s=10t^3-15t^4+6t^5.
#  chi~2 = s(ln(r/rho_a)/La) on [rho_a,rho_b];  chi1 = 1 - s(ln(r/rho_c')/Lc) on [rho_c',rho_c];  phi := chi~2*chi1.
# Radial phi: phi' = s'/(rL) ; phi'' = (s''/L - s')/(r^2 L) ; |Hess phi|_F^2 = phi''^2 + (phi'/r)^2.
# (A) exterior piece  Pi2(C_{chi2} v_e) = curl^T(chi~2 psi_e):
#   ||grad Pi2 v_e|| <= ||grad v_e||_{L2(R2)} + 2 ||chi~2'||_{L2} sup_ring|v_e| + ||psi_e Hess chi~2||_{L2},
#   sup_ring|v_e| <= sup W|v_e| / sqrt(1+rho_a)  (W^2 >= 1+r),   |psi_e(r,.)| <= (1+pi) r sup W|v_e|   (W>=1; psi_0(1)=0 gauge + osc on circle <= pi r sup|u_r|)
#   => G_e = 1/theta_O + 2 A1/sqrt(1+rho_a) + (1+pi) A2,   A1 = ||grad chi~2||_{L2}, A2 = ||r Hess chi~2||_{L2}
# (B) core piece  Pi2(C_{chi1} v_c) = curl^T(phi psi_c), v_c = 0 at r=1 (no-slip), psi_c(1)=0:
#   int|u(r,.)|^2 dth <= ln r ||grad u||^2 ;  int|psi(r,.)|^2 dth <= Psi(r)^2 ||grad u||^2, Psi(r) <= (r-1) sqrt(ln r)
#   => G_c = 1 + 2 B1 + B2,  B1^2 = 2pi int phi'^2 ln r r dr,  B2^2 = 2pi int Psi^2 |Hess phi|^2 r dr   (X_c = energy norm ||grad u||, 154)
from flint import arb, acb, ctx
ctx.prec = 80
pi = arb.pi(); nu = arb(2)/65
ra, rb, rcp, rc = arb('28.9'), arb('34.7'), arb(37), arb(50)
La, Lc = (rb/ra).log(), (rc/rcp).log()
thO = nu*arb('0.4')*arb(2490)
s1 = lambda t: 30*t**2*(1-t)**2
s2 = lambda t: 60*t - 180*t**2 + 120*t**3
def integ(f, a, b):
    return acb.integral(lambda x, _: f(x), acb(a), acb(b)).real
# ring integrals in t, r = r0 e^{Lt}, r dr = L r^2 dt
def ring(r0, L, sign):
    dphi = lambda t: sign*s1(t)/(r0*(L*t).exp()*L)
    def hess2(t):
        r = r0*(L*t).exp()
        d2 = sign*(s2(t)/L - s1(t))/(r*r*L)
        d1 = sign*s1(t)/(r*L)
        return d2*d2 + (d1/r)**2
    rr = lambda t: r0*(L*t).exp()
    A1 = (2*pi*integ(lambda t: dphi(t)**2*L*rr(t)**2, 0, 1)).sqrt()
    A2 = (2*pi*integ(lambda t: rr(t)**2*hess2(t)*L*rr(t)**2, 0, 1)).sqrt()
    B1 = (2*pi*integ(lambda t: dphi(t)**2*rr(t).log()*L*rr(t)**2, 0, 1)).sqrt()
    B2 = (2*pi*integ(lambda t: ((rr(t)-1)**2*rr(t).log())*hess2(t)*L*rr(t)**2, 0, 1)).sqrt()
    return A1, A2, B1, B2
A1, A2, B1a, B2a = ring(ra, La, 1)
_, _, B1c, B2c = ring(rcp, Lc, -1)
print('A1 = ||grad chi2~||    =', A1.str(8), '  (closed form sqrt(20pi/(7La)) =', (20*pi/(7*La)).sqrt().str(8), ')')
print('A2 = ||r Hess chi2~||  =', A2.str(8))
Ge = 1/thO + 2*A1/(1+ra).sqrt() + (1+pi)*A2
B1 = (B1a**2 + B1c**2).sqrt(); B2 = (B2a**2 + B2c**2).sqrt()
Gc = 1 + 2*B1 + B2
print('theta_O =', thO.str(8))
print('G_e = 1/theta_O + 2A1/sqrt(1+rho_a) + (1+pi)A2 =', Ge.str(8))
print('B1 (ring a, ring c, total) =', B1a.str(6), B1c.str(6), B1.str(8))
print('B2 (ring a, ring c, total) =', B2a.str(6), B2c.str(6), B2.str(8))
print('G_c = 1 + 2B1 + B2 =', Gc.str(8))
lamO = arb('0.4')
print('L_Omega^new = 2 lam_Omega theta max(G_c, G_e/theta_X) = theta*max(%s, %s/theta_X)' % ((2*lamO*Gc).str(8), (2*lamO*Ge).str(8)))
print('  crossover theta_X* = G_e/G_c =', (Ge/Gc).str(8))
# Y0^e ring coefficients (orbit field u_k on [rho_a,rho_b], k != 0):
#   ||grad Pi2 u_k||_{L2} <= ||grad u_k||_{L2(r>=rho_a)} + 2 A1 sup_ring|u_k| + A2 sup_ring|psi_k|/r
print('Y0 ring coefficients: 2A1 =', (2*A1).str(8), ' A2 =', A2.str(8))
