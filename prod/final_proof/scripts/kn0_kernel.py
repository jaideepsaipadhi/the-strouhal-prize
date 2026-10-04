# 99_KNONZERO_LIFT §1: RIGOROUS upper bounds for the k != 0 Lemma 3' kernel constants
#   Lambda_R(k) = sup_{|x|>=100} W(x) ||E_k(x-.)||_{L2(C)},  C = {98<=|y|<=100}
#   Lambda_c(k) = sup_{|x|>=100} W(x) ||E_k(x-.)||_{L2(S_rho)}, rho = 98, 99 (circle measures of route (ii))
#   Lambda_h    = sup_{|x|>=100} W(x) ||grad N(x-.)||_{L2(98<=|y|<=99)}   (k-free Laplace term of route (ii))
# E_k = P G_lambda, lambda = i k Om (Om = the approximate frequency Omega-bar used in the operator; a point value).
# Method (proofs in 99 §1):
#  [P]  Plancherel: ||E_k(x-.)||_{L2(C)} <= ||E_k||_{L2(R^2)} = P_k,  P_k^2 = (2pi)^-2 int dxi / ((k Om + xi1)^2 + nu^2|xi|^4)
#       = (2pi)^-2 int_R pi/(2 nu^2 |c| Re sqrt c) dxi1,  c = xi1^2 + i(k Om + xi1)/nu  (inner xi2 integral in closed form).
#       arb (acb.integral), tails |xi1| > X bounded analytically.  Used on the NEAR region 100 <= |x| <= R_n with W <= Wmax(R_n).
#  [F]  FAR region |x| > R_n: pointwise majorant |E_k(z)|_F <= b_k(|z|) (radial, decreasing),
#       b_k = sqrt2 g_k + (1/(k Om)) (sqrt2/(2 pi rho^2) + l1(rho)),  g_k = (2 pi nu)^-1 sqrt(pi/(2 alpha rho)) e^{-(alpha-a) rho},
#       l1 = radial majorant of int_0^inf |nu dd Gamma_t - d1 ddd Psi_t|(z - t e1) dt   (heat-Leray + one integration by parts).
#       ||b(|x-.|)||_{L2(C)} by UPPER cell sums (b decreasing, cell distance minimised), W <= sqrt((1+D)(1+2D)).
#  [c]  circles: same radial majorant, upper cell sums on S_rho.
#  [h]  Lambda_h: radial exact formula, arb on D-intervals.
# Labels: [P], [h] arb (C-R).  [F], [c]: rigorous formulas; the l1 table is a float quadrature of an explicit
#   positive majorant with a 2% safety factor and a checked monotone envelope (C-R(float), see 99 §1.4).
# Usage: python3 kn0_kernel.py [Om] [Kmax]     (defaults Om = 0.436271 (05), Kmax = 400; ~4 min)
import sys, json, math, time, os
import numpy as np
from scipy.integrate import quad
from flint import arb, acb, ctx
HERE = os.path.dirname(os.path.abspath(__file__))
ctx.prec = 64
nu_f = 2/65; a_f = 1/(2*nu_f)
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.436271
KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 400
nu = arb(2)/65

# ------------------------------------------------------------------ [P] Plancherel, arb
def P2_arb(k, Om=OM, X=arb(10)**5):
    lam = arb(k)*arb(Om)          # Om is the exact binary value of the float OM
    def f(x, analytic):
        Q = x**4 + (lam + x)**2/nu**2
        c = Q.sqrt(analytic=analytic)
        rp = ((c + x*x)/2).sqrt(analytic=analytic)
        return acb.pi()/(2*nu**2*c*rp)
    lm = float(k*Om)
    pts = [-X, arb(-2*lm), arb(-lm), arb(-lm/2), arb(0), arb(lm), X]
    s = acb(0)
    for p, q in zip(pts[:-1], pts[1:]):
        s += acb.integral(f, p, q, rel_tol=1e-9)
    # |xi1| > X: |c| >= xi1^2, Re sqrt c >= |xi1|  ->  integrand <= pi/(2 nu^2 |xi1|^3); both tails <= pi/(2 nu^2 X^2)
    tail = arb.pi()/(2*nu**2*X**2)
    lo = s.real/(4*arb.pi()**2); hi = (s.real + tail)/(4*arb.pi()**2)
    return arb(hi.upper())        # upper bound on P_k^2 (as an exact arb point)

def P_up(k):
    return float(P2_arb(k).sqrt().upper())

def P2_env(ka, kb, Om=OM, X=arb(10)**5):
    # upper bound of P(lam)^2 for ALL lam in [ka Om, kb Om]: the integrand is decreasing in A = |lam + xi1|, so replace A by
    # its minimum over the lam-interval, dist(xi1, [-lam_b, -lam_a]) (0 on that interval).
    la, lb = arb(ka)*arb(Om), arb(kb)*arb(Om)
    def mk(Afun):
        def f(x, analytic):
            A = Afun(x)
            c = (x**4 + A*A/nu**2).sqrt(analytic=analytic)
            rp = ((c + x*x)/2).sqrt(analytic=analytic)
            return acb.pi()/(2*nu**2*c*rp)
        return f
    fL = mk(lambda x: -(lb + x)); fM = mk(lambda x: 0*x); fR = mk(lambda x: la + x)
    lbf, laf = float(kb*Om), float(ka*Om)
    s = acb(0)
    for p, q in ((-X, arb(-2*lbf)), (arb(-2*lbf), -lb)):
        s += acb.integral(fL, p, q, rel_tol=1e-9)
    s += acb.integral(fM, -lb, -la, rel_tol=1e-9)
    for p, q in ((-la, arb(-laf/2)), (arb(-laf/2), arb(0)), (arb(0), arb(laf)), (arb(laf), X)):
        s += acb.integral(fR, p, q, rel_tol=1e-9)
    tail = arb.pi()/(2*nu**2*X**2)
    return arb(((s.real + tail)/(4*arb.pi()**2)).upper())

# analytic large-k bound (99 Lemma K2): P(lam)^2 <= (1/(4 sqrt2 pi nu^2)) (2^{3/2} nu^{3/2} lam^{-1/2} + 12 nu/lam)
def P_asym(k):
    # 99 Lemma K2: P(lam)^2 <= 18/(4 sqrt2 pi nu lam)   (all lam > 0)
    lam = k*OM
    return math.sqrt(18/(4*math.sqrt(2)*math.pi*nu_f*lam))

# ------------------------------------------------------------------ [h] Lambda_h, arb
def Lh_arb(Dlo, Dhi):
    # sup over D in [Dlo,Dhi] of sqrt((1+D)(1+2D)) * (1/2pi) sqrt(pi log((D^2-98^2)/(D^2-99^2)))  (both factors monotone)
    Wd = ((1 + Dhi)*(1 + 2*Dhi)).sqrt()
    g = (arb.pi()*((Dlo**2 - 98**2)/(Dlo**2 - 99**2)).log()).sqrt()/(2*arb.pi())
    return Wd*g

# ------------------------------------------------------------------ [F] radial majorants (float, explicit)
def f3(u):
    n = u*np.exp(-u) - 1 + np.exp(-u)
    return np.sqrt((2*u*u*np.exp(-u) + np.abs(n))**2 + 3*n*n)
_ug = np.concatenate([np.linspace(0, 5, 20001)[1:], np.geomspace(5, 1e7, 20001)[1:]])
_h = f3(_ug)*_ug**-1.5
_hbar = np.maximum.accumulate(_h[::-1])[::-1]*1.001     # sup_{u' >= u} h(u') on the grid (+0.1%)
def hbar(u0):
    i = np.searchsorted(_ug, u0, side='right') - 1
    i = np.clip(i, 0, len(_ug) - 1)
    # between grid points: sup over u' >= u0 <= suffix max from the grid point below (grid dense; h smooth)
    return np.where(u0 >= _ug[-1], 2.05*np.maximum(u0, 1)**-1.5, _hbar[i])
def Ebar(u0):
    u = np.maximum(u0, 0.5); return (2*u + 1)*np.exp(-u)

_gx, _gw = np.polynomial.legendre.leggauss(24)
def ell1(r):
    # radial majorant of L1(z) at |z| = r:  rho(t) >= |r - t|  =>  u >= u0 = (r-t)^2/(4 nu t)
    # vectorised composite Gauss (24 pts/panel) on panels graded geometrically towards t = r, 0 and infinity;
    # cross-checked against scipy.quad in 99 §1.4 (rel. diff < 1e-6); 2% safety factor applied.
    def ig(t):
        u0 = (r - t)**2/(4*nu_f*t)
        return Ebar(u0)/(8*np.pi*nu_f*t*t) + hbar(u0)/(np.pi*(4*nu_f*t)**1.5)
    w = math.sqrt(4*nu_f*r)
    left = r - np.geomspace(min(w, r)*1e-3, r*(1-1e-9), 60)[::-1]      # from ~0 up to r
    right = r + np.geomspace(w*1e-3, max(1e7, 1e4*r), 90)
    e = np.concatenate([[r*1e-9], left, [r], right])
    e = np.unique(e)
    a, b = e[:-1], e[1:]
    T = (0.5*(b - a))[:, None]*_gx[None, :] + (0.5*(a + b))[:, None]
    tot = np.sum(ig(T)*(0.5*(b - a))[:, None]*_gw[None, :])
    tail = 2.1/(2*max(1e7, 1e4*r)**2)          # t > tmax: integrand <= 2.05/(pi (t-r)^3)-type bound, crude
    return (tot + tail)*1.02

_rg = np.geomspace(0.5, 2e6, 400)
t0 = time.time()
_l1 = np.array([ell1(r) for r in _rg])
# monotone check + envelope: use l1 at the LEFT end of each cell (valid iff decreasing; checked)
_mono = bool(np.all(np.diff(_l1) < 0))
_rl1 = _rg*_l1
def l1_up(rho):
    rho = np.asarray(rho, float)
    i = np.searchsorted(_rg, rho, side='right') - 1
    big = rho >= _rg[-1]
    i = np.clip(i, 0, len(_rg) - 1)
    return np.where(big, _rl1[-1]*1.05/np.maximum(rho, 1), _l1[i])

def alpha(k):
    q = np.sqrt(a_f**2 + 1j*k*OM/nu_f); return q.real
def b_k(k, rho):
    al = alpha(k); kap = al - a_f
    g = (1/(2*np.pi*nu_f))*np.sqrt(np.pi/(2*al*rho))*np.exp(-kap*rho)
    lei = (np.sqrt(2)/(2*np.pi*rho**2) + l1_up(rho))/(k*OM)
    return np.sqrt(2)*g + lei

# upper cell sums on the collar and on circles, x = (D, 0) (annulus is rotation invariant)
NRHO, NPHI = 8, 1200
_phie = np.concatenate([np.geomspace(1e-7, np.pi, NPHI)])
_phie = np.concatenate([[0.0], _phie])
def dist_min(D, rho_lo, rho_hi, phi_lo):
    # min distance from (D,0), D >= 100, to the cell {rho_lo <= rho <= rho_hi, |phi| >= phi_lo}:
    # d^2 = D^2 + rho^2 - 2 D rho cos(phi) is increasing in |phi| on [0, pi] for fixed rho, and convex in rho with
    # minimiser rho = D cos(phi): take phi = phi_lo and rho = clip(D cos phi_lo, rho_lo, rho_hi).
    rs = np.clip(D*np.cos(phi_lo), rho_lo, rho_hi)
    return np.sqrt(np.maximum(D*D + rs**2 - 2*D*rs*np.cos(phi_lo), 0))
def collar_norm2(k, D):
    re = np.linspace(98, 100, NRHO + 1)
    s = 0.0
    for r0, r1 in zip(re[:-1], re[1:]):
        dm = np.maximum(dist_min(D, r0, r1, _phie[:-1]), 1e-300)
        b = b_k(k, dm)
        area = 0.5*(r1*r1 - r0*r0)*np.diff(_phie)*2        # both signs of phi
        s += np.sum(b*b*area)
    return s
def circle_norm2(k, D, rho):
    dm = np.maximum(dist_min(D, rho, rho, _phie[:-1]), 1e-300)
    b = b_k(k, dm); return np.sum(b*b*rho*np.diff(_phie)*2)
def Wmax(D): return math.sqrt((1 + D)*(1 + 2*D))

def far_bound(k, Rn, norm2, Dmax=2e5, n=90):
    # sup over D >= Rn:  W(D_{i+1}) * sqrt(norm2 at D_i)  (distances increase with D on the ray; W increasing)
    Ds = np.concatenate([np.geomspace(Rn, Dmax, n)])
    vals = [norm2(k, D) for D in Ds]
    best = max(Wmax(Ds[i + 1])*math.sqrt(vals[i]) for i in range(len(Ds) - 1))
    # D >= Dmax: b(d) <= b(D - 100); ||.||^2 <= |C| b(D-100)^2; W <= sqrt2 (D+1);  b ~ c/(D-100): bounded by value at Dmax x 1.02
    tailv = math.sqrt(2)*(Dmax + 2)*math.sqrt(math.pi*(100**2 - 98**2))*b_k(k, Dmax - 100)
    return max(best, 1.02*tailv)

if __name__ == "__main__":
    T0 = time.time()
    print(f"nu = 2/65, a = {a_f}, Om-bar = {OM}   (l1 table {len(_rg)} radii, {time.time()-t0:.1f}s; strictly decreasing: {_mono})")
    print("l1 majorant  r*l1(r):", {float(f'{r:.3g}'): round(float(r*v), 3) for r, v in zip(_rg[::70], _l1[::70])})
    # ---------------- Lambda_h
    Ds = [arb(100) + arb(j)/200 for j in range(0, 200)] + [arb(101)*arb(1.05)**j for j in range(0, 300)]
    Lh = max(float(Lh_arb(Ds[i], Ds[i + 1]).upper()) for i in range(len(Ds) - 1))
    Dinf = float(Ds[-1].upper())
    # D >= Dinf: log(1+x)<=x -> g <= (1/2pi) sqrt(pi*197/(D^2-99^2)); W <= sqrt((1+D)(1+2D)) -> product <= 5.61*(1+...) < Lh
    tailh = math.sqrt((1 + Dinf)*(1 + 2*Dinf))*math.sqrt(math.pi*197/(Dinf**2 - 99**2))/(2*math.pi)
    print(f"\n[h] Lambda_h <= {Lh:.5f}  (arb, 499 D-cells on [100, {Dinf:.3g}]; tail D > {Dinf:.3g}: <= {tailh:.3f})")
    # ---------------- P_k
    ks = list(range(1, 290)) + list(range(290, KMAX + 1, 10)) + [500, 700, 1000, 1500, 2000]
    P = {}
    for k in ks:
        P[k] = P_up(k)
    mono = all(P[ks[i + 1]] <= P[ks[i]] for i in range(len(ks) - 1))
    print(f"\n[P] arb Plancherel P_k (upper), {len(ks)} values in {time.time()-T0:.0f}s; decreasing on the list: {mono}")
    print("   ", {k: round(P[k], 5) for k in (1, 2, 4, 8, 16, 32, 64, 128, 256, 289, 290, 400, 1000, 2000)})
    Penv = max(float(P2_env(k, k + 10).sqrt().upper()) for k in range(290, 3000, 10))
    print(f"    lam-interval envelope: sup over ALL real k in [290, 3000] of P_k <= {Penv:.5f}   ({time.time()-T0:.0f}s)")
    print(f"    analytic bound P_asym(3000) = {P_asym(3000):.4f}; P_asym decreasing -> sup_(k>=290) P_k <= max(env, P_asym(3000)) = {max(Penv, P_asym(3000)):.5f}")
    # ---------------- Lambda_R(k), Lambda_c(k)
    Rns = [101, 102, 104, 106, 108, 110, 113, 116, 120, 125, 130, 140, 150, 170, 200, 250, 300]
    out = {}
    kl = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64, 80, 100, 128, 160, 200, 256, 289, 290, 320, 360, 400]
    print("\n[R] Lambda_R(k) <= min_Rn max(Wmax(Rn) P_k, Far_k(Rn));  [c] Lambda_c(k) (circles 98, 99, max)")
    print("    k   |  P_k     | best Rn | near      far      | Lambda_R_bd | 79 IND  |  Lambda_c_bd (98 / 99)")
    ind79 = {1: 239.6, 2: 219.0, 4: 167.1, 8: 110.8, 16: 72.6, 32: 48.7, 64: 34.5, 128: 25.1, 256: 18.2, 400: 14.8}
    for k in kl:
        best = None
        for Rn in Rns:
            near = Wmax(Rn)*P[k]
            if best is not None and near >= best[0]: break
            far = far_bound(k, Rn, collar_norm2)
            v = max(near, far)
            if best is None or v < best[0]: best = (v, Rn, near, far)
        lc = [far_bound(k, 100.0, lambda kk, D, rr=rr: circle_norm2(kk, D, rr)) for rr in (98.0, 99.0)]
        out[k] = dict(LR=best[0], Rn=best[1], near=best[2], far=best[3], Lc98=lc[0], Lc99=lc[1], P=P[k])
        print(f"  {k:4d}  | {P[k]:.5f} | {best[1]:5d}   | {best[2]:8.2f} {best[3]:8.2f} | {best[0]:9.2f}   | {ind79.get(k, float('nan')):6.1f}  | "
              f"{lc[0]:9.2f} / {lc[1]:9.2f}   ({time.time()-T0:.0f}s)", flush=True)
    json.dump(dict(Om=OM, Lh=Lh, Psup_ge290=max(Penv, P_asym(3000)), P={str(k): v for k, v in P.items()}, table={str(k): v for k, v in out.items()},
                   l1_decreasing=_mono), open(os.path.join(HERE, 'kn0_kernel.json'), 'w'), indent=1)
    print(f"done {time.time()-T0:.0f}s -> kn0_kernel.json")
