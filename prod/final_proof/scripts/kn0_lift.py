# 99_KNONZERO_LIFT §2: the high-m sector ("trace lift", psi''(100) free) on the REAL annulus 1 < r < R = 100,
# true time-periodic base flow, all couplings.  Lemma 99-L (PROVED in 99 §2):
#   for every u in the sector (modes |m| > M, u = 0 on r = 1 and r = R, psi_rr(R) free), phi := zeta - H zeta in H^1_0,
#   -P Lap u = curl^perp phi,  ||P Lap u|| = ||grad phi||,  ||Lap u||^2 = ||grad phi||^2 + ||grad H||^2, and
#   Re <L u, -P Lap u> >= (nu - beta_U(M) - rho_Om(M)) ||P Lap u||^2,   ||grad H|| <= gamma(M) ||grad phi||,
#   so  ||P Lap u|| <= ||f|| / (nu - beta_U - rho_Om),  ||Lap u|| <= sqrt(1+gamma^2) ||f|| / (nu - beta_U - rho_Om).
# Per mode m the constants are exact 2x2 eigenvalue problems (basis h1 = (r/R)^m, h2 = r^-m; Riesz representers q_j in
# H^1_0 with the full Dirichlet form):  beta_U^2 = lmax(G^-1 G_U G^-1 Q),  gamma^2 = lmax(G^-1 D G^-1 Q).
# G_U uses the radial step majorant  Ubar(r)^2 <= U_out^2 (r >= r*) , U_all^2 (r < r*),  Ubar = sup_{theta,t} |U|.
# Usage: python3 kn0_lift.py [U_out] [U_all] [r_star] [G_Om]     (defaults 1.25 2.0 90 1e3; ~1 min)
import sys, math, time
from flint import arb, arb_mat, ctx
ctx.prec = 200
R = arb(100)
U_out = arb(sys.argv[1]) if len(sys.argv) > 1 else arb("1.25")
U_all = arb(sys.argv[2]) if len(sys.argv) > 2 else arb(2)
RS = arb(sys.argv[3]) if len(sys.argv) > 3 else arb(90)
G_Om = arb(sys.argv[4]) if len(sys.argv) > 4 else arb(1000)
nu = arb(2)/65

def I(p, a, b):
    """int_a^b r^p * r dr (exact)"""
    if p == -2: return (b/a).log()
    return (b**(p + 2) - a**(p + 2))/(p + 2)

class Poly:
    # finite sum  sum_p c_p r^p  (p integer), coefficients arb
    def __init__(self, d): self.d = {k: v for k, v in d.items()}
    def __mul__(self, o):
        out = {}
        for p, c in self.d.items():
            for q, e in o.d.items(): out[p + q] = out.get(p + q, arb(0)) + c*e
        return Poly(out)
    def integ(self, a, b): return sum((c*I(p, a, b) for p, c in self.d.items()), arb(0))

def mode(m):
    one = arb(1)
    Rm = R**(-m)
    h1 = Poly({m: Rm}); h2 = Poly({-m: one})
    # q1: L_m q = h1, q(1)=q(R)=0.  particular: -Rm r^{m+2}/(4(m+1)).   q2: particular r^{2-m}/(4(m-1)).
    def solveAB(part):   # part: Poly; find A r^m + B r^-m with q(1)=q(R)=0
        v1 = sum(part.d.values(), arb(0)); vR = sum((c*R**p for p, c in part.d.items()), arb(0))
        # [1 1; R^m R^-m] [A;B] = [-v1; -vR]
        a11, a12, a21, a22 = one, one, R**m, R**(-m)
        det = a11*a22 - a12*a21
        A = (-v1*a22 + vR*a12)/det; B = (-a11*vR + a21*v1)/det
        return Poly({**part.d, m: part.d.get(m, arb(0)) + A, -m: part.d.get(-m, arb(0)) + B})
    q1 = solveAB(Poly({m + 2: -Rm/(4*(m + 1))}))
    q2 = solveAB(Poly({2 - m: one/(4*(m - 1))}))
    hs = [h1, h2]; qs = [q1, q2]
    G = [[(hs[i]*hs[j]).integ(one, R) for j in range(2)] for i in range(2)]
    Q = [[(qs[i]*hs[j]).integ(one, R) for j in range(2)] for i in range(2)]
    Q = [[(Q[0][0]), (Q[0][1] + Q[1][0])/2], [(Q[0][1] + Q[1][0])/2, Q[1][1]]]   # symmetric in exact arithmetic
    # Dirichlet form: h1,h2 are D-orthogonal; D11 = m(1 - R^-2m), D22 = m(1 - R^-2m)  (see 99 §2.3)
    D = [[m*(1 - R**(-2*m)), arb(0)], [arb(0), m*(1 - R**(-2*m))]]
    GU = [[U_out**2*G[i][j] + (U_all**2 - U_out**2)*(hs[i]*hs[j]).integ(one, RS) for j in range(2)] for i in range(2)]
    Gm, Qm, Dm, GUm = (arb_mat(x) for x in (G, Q, D, GU))
    Gi = Gm.inv()
    def lmax(M):
        tr = M[0, 0] + M[1, 1]; det = M[0, 0]*M[1, 1] - M[0, 1]*M[1, 0]
        return (tr + (tr*tr - 4*det).sqrt())/2
    beta2 = lmax(Gi*GUm*Gi*Qm)
    gam2 = lmax(Gi*Dm*Gi*Qm)
    b0 = lmax(Gi*Qm)                          # plain beta^2 (U = 1)
    return beta2.sqrt(), gam2.sqrt(), b0.sqrt()

def rho_Om(M):
    # reaction term (u.grad Omega-bar): |<u.grad Om, phi>| <= sup(r^2|grad Om|) ||u/r|| ||phi/r|| <= 2 G_Om R^2/m^3 ||grad phi||^2
    return 2*G_Om*R**2/arb(M + 1)**3

if __name__ == "__main__":
    t0 = time.time()
    print(f"nu = 2/65 = {float(nu):.6f};  U_out = {U_out} (r >= {RS}), U_all = {U_all}, G_Om = {G_Om} (plug-ins, P10-2)")
    print("\n[1] per-mode exact constants vs closed forms  beta_o = R/(2 sqrt((m+1)(m+2))),  gamma_o^2 = m/(2(m+2))")
    for m in (604, 1000, 2000, 3000, 5000, 10000, 30000):
        bU, g, b0 = mode(m)
        print(f"  m={m:6d}: beta(U=1) = {float(b0.upper()):.6e} (closed {100/(2*math.sqrt((m+1)*(m+2))):.6e}); "
              f"beta_U = {float(bU.upper()):.6e} (U_out*closed {float(U_out)*100/(2*math.sqrt((m+1)*(m+2))):.6e}); "
              f"gamma^2 = {float((g*g).upper()):.6f} (closed {m/(2*(m+2)):.6f})   ({time.time()-t0:.1f}s)", flush=True)
    print("\n[2] Lemma 99-L thresholds: sup over m > M taken as the value at m = M+1 (monotone: 99 §2.4, checked below)")
    print("    M      | beta_U(M+1) | rho_Om  | nu-beta-rho | C_stokes=1/(..) | gamma^2 | C_hm = sqrt(1+g^2)/(..)")
    rows = []
    for M in (603, 1500, 2000, 2031, 2100, 2300, 2500, 2750, 3000, 3500, 4000, 5000, 6000, 8000, 12000):
        bU, g, _ = mode(M + 1)
        den = nu - bU - rho_Om(M)
        if den > 0:
            Cs = 1/den; Ch = (1 + g*g).sqrt()/den
            print(f"  {M:6d}   | {float(bU.upper()):.5e} | {float(rho_Om(M).upper()):.1e} | {float(den.lower()):.5e} | "
                  f"{float(Cs.upper()):10.3f}      | {float((g*g).upper()):.5f} | {float(Ch.upper()):9.3f}")
        else:
            print(f"  {M:6d}   | {float(bU.upper()):.5e} | {float(rho_Om(M).upper()):.1e} | {float(den.upper()):+.3e} | not coercive")
    # monotonicity check of beta_U(m), gamma(m) in m on a dense sample (both decrease / increase towards the limit 1/2)
    prev = None; okb = True; gmax = arb(0)
    for m in list(range(2000, 2200)) + list(range(2200, 40000, 97)):
        bU, g, _ = mode(m)
        if prev is not None and not (bU < prev): okb = False
        prev = bU; gmax = max(gmax, (g*g).upper()) if isinstance(gmax, arb) else gmax
    print(f"\n[3] beta_U(m) strictly decreasing on the sample m in [2000, 40000]: {okb};  max gamma^2 on the sample: {float(arb(gmax).upper()):.6f}")
    print("    m > 40000: analytic bounds of 99 §2.4 (beta_U <= U_out R/(2 sqrt((m+1)(m+2))) + 1e-300, gamma^2 <= m/(2(m-2)) + 1e-300)")
    print(f"done {time.time()-t0:.0f}s")
