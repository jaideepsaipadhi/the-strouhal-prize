# 162 §2: DIRECTION-RESOLVED, SHIFTED half-plane Plancherel bound for the k != 0 kernel E_k, arb, Omega an interval.
#
#   h_b(theta)^2 := int_{ z . e_theta >= b } |E_k(z)|_F^2 dz,      e_theta = (cos theta, sin theta), b >= 0.
# For |x| = D >= 100 at angle theta, x - C lies in { z . e_theta >= D - 100 }, so ||E_k(x - .)||_{L2(C)} <= h_{D-100}(theta).
#
# Fourier (f^ = int f e^{-i xi.z}):  E^ = eta eta^T / (|xi|^2 d),  eta = xi^perp,  d = nu|xi|^2 + i(mu + xi_1),  mu = k Omega.
# Rotated coordinates xi = sigma e_theta + tau e_theta^perp; |.|_F is rotation invariant, entries tau^2, -sigma tau (x2), sigma^2.
# For fixed tau, den(sigma) = (sigma^2+tau^2) nu (sigma - p2)(sigma - p3),  p1 = i|tau|,  p2 = i y+,  p3 = i y-,
#   y+- = (-c +- sqrt(Delta))/(2 nu),  Delta = c^2 + 4 nu^2 tau^2 + 4 i nu (mu - tau S),  c = cos theta, S = sin theta.
# Re Delta > 0, so the principal sqrt is analytic and Re y+ > 0 > Re y- (UHP pole p2, LHP pole p3; no crossing).
# f~(s, tau) = (2 pi)^-1 int f^ e^{i sigma s} d sigma = i sum_{UHP} Res  (s > 0), and
#   int_b^inf |f~|^2 ds = sum_{j,l in {1,2}} A_j conj(A_l) (tau^2 + p_j conj p_l)^2 i e^{i(p_j - conj p_l) b} / (p_j - conj p_l)
# (summed over the three entries with weights 1, 2, 1: sum_e w_e N_e(p_j) conj N_e(p_l) = (tau^2 + p_j conj p_l)^2),
#   A_1 = 1/(2 p1 nu (p1-p2)(p1-p3)),  A_2 = 1/((p2^2+tau^2) nu (p2-p3)).
#   h_b^2 = (2 pi)^-1 int_R dtau [ ... ].
# Rigour: upper Riemann sums over tau-cells with ALL of (tau, theta, mu) as arb balls (sup over the cell / theta-cell / Omega
# piece); adaptive bisection; a cell whose ball is non-finite or wide falls back to the proved full-line bound
#   (2 pi)^-1 int |E^(sigma,tau)|^2 d sigma <= (2 pi)^-1 (2 s0/m^2 + 2/(3 nu^2 s0^3)),  |d| >= max(nu|xi|^2, mu - |xi|) >= m*,
#   m* = mu - rho*,  nu rho*^2 + rho* = mu,  s0 = sqrt(m*/nu);
# tails |tau| > T: <= 1/(8 pi nu^2 T^2) (|d| >= nu |xi|^2).  First cell [0, tau0] (both signs): fallback bound.
# Checked in float (hproto) against h_0(theta)^2 + h_0(theta+pi)^2 = P_k^2 to 1e-6.
# Usage: python3 ka2_half.py k [Om_lo Om_hi] [NT]  -> ka2_out/half_k{k}.json
import sys, os, json, math, time
from flint import arb, acb, ctx
ctx.prec = 80
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'ka2_out'); os.makedirs(OUT, exist_ok=True)
NU = arb(2)/65
PI = arb.pi()
I = acb(0, 1)
BS = [0.0, 0.01, 0.03, 0.1, 0.33, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0]      # shifts b (x-cells with D0 - 100 >= b)
OM_LO, OM_HI = 0.436, 0.442

def ball(lo, hi):
    lo, hi = arb(lo), arb(hi)
    return (lo + hi)/2 + arb(0, ((hi - lo)/2).upper()) if True else None
def aball(lo, hi):
    m = (arb(lo) + arb(hi))/2; r = (arb(hi) - arb(lo))/2
    return arb(m.mid(), (r.upper() + m.rad()))

def fallback(mu_lo):
    """sup_tau (2pi)^-1 int |E^|^2 dsigma, valid for all theta, b, mu >= mu_lo."""
    rho = (-1 + (1 + 4*NU*mu_lo).sqrt())/(2*NU)
    m = mu_lo - rho
    m = arb(m.lower())
    s0 = (m/NU).sqrt()
    return arb(((2*s0/(m*m) + 2/(3*NU*NU*s0**3))/(2*PI)).upper())

def integrand(tau_a, sgn, c, S, mu, bs):
    """ball enclosure of int_b^inf |f~(s,tau)|^2 ds for tau = sgn*tau_a (tau_a > 0 ball), all b in bs. returns list of arb."""
    tau = tau_a if sgn > 0 else -tau_a
    t2 = tau_a*tau_a
    Dl = acb(c*c + 4*NU*NU*t2, 4*NU*(mu - tau*S))
    sq = Dl.sqrt()
    yp = (-c + sq)/(2*NU); ym = (-c - sq)/(2*NU)
    p1 = acb(0, tau_a); p2 = I*yp; p3 = I*ym
    A1 = 1/(2*p1*NU*(p1 - p2)*(p1 - p3))
    A2 = 1/((p2*p2 + t2)*NU*(p2 - p3))
    q1 = tau_a                      # Im p1
    q2 = yp.real                    # Im p2 > 0
    T11 = abs(A1)**2*(t2 + t2)**2/(2*q1)
    T22 = abs(A2)**2*(t2 + abs(p2)**2)**2/(2*q2)
    al = p1 - p2.conjugate()
    X12 = A1*A2.conjugate()*(t2 + p1*p2.conjugate())**2*I/al
    out = []
    for b in bs:
        if b == 0:
            v = T11 + T22 + 2*X12.real
        else:
            bb = arb(b)
            v = T11*(-2*q1*bb).exp() + T22*(-2*q2*bb).exp() + 2*(X12*(I*al*bb).exp()).real
        out.append(v)
    return out

def hb2(th_lo, th_hi, mu_lo, mu_hi, bs=BS, ratio=1.02, tau0=1e-7, T=None, maxdepth=14, reltol=0.02, FB=None):
    """upper bounds of sup_{theta in [th_lo,th_hi], mu in [mu_lo,mu_hi]} h_b(theta)^2 for b in bs (list of floats)."""
    th = aball(th_lo, th_hi); c = th.cos(); S = th.sin()
    mu = aball(mu_lo, mu_hi)
    if FB is None: FB = fallback(arb(mu_lo))
    FBf = FB
    if T is None:
        T = max(2000.0, 50*math.sqrt(mu_hi/(2/65)))
    nb = len(bs)
    acc = [arb(0)]*nb
    nfb = 0
    def cell(a, b_, sgn, depth):
        nonlocal nfb
        ta = aball(a, b_)
        w = arb(b_) - arb(a)
        vals = integrand(ta, sgn, c, S, mu, bs)
        v0 = vals[0]
        ok = v0.is_finite() and all(v.is_finite() for v in vals)
        if ok:
            ups = [arb(v.upper()) for v in vals]
            wide = v0.rad() > reltol*abs(v0.mid()) + arb(10)**-30
        else:
            wide = True
        if wide and depth < maxdepth:
            m = math.sqrt(a*b_) if a > 0 else 0.5*(a + b_)
            r1 = cell(a, m, sgn, depth + 1); r2 = cell(m, b_, sgn, depth + 1)
            return [x + y for x, y in zip(r1, r2)]
        if not ok:
            nfb += 1
            return [w*FBf]*nb
        return [w*min(u, FBf) if u > FBf else w*u for u in ups]
    edges = [tau0]
    while edges[-1] < T:
        edges.append(min(edges[-1]*ratio, T))
    for sgn in (1, -1):
        for a, b_ in zip(edges[:-1], edges[1:]):
            r = cell(a, b_, sgn, 0)
            acc = [x + y for x, y in zip(acc, r)]
    first = 2*arb(tau0)*FBf
    tail = 1/(8*PI*NU*NU*arb(T)**2)
    res = [arb(((x/(2*PI)) + first/(2*PI) + tail).upper()) for x in acc]
    # h_b^2 is non-increasing in b: enforce (valid since each value bounds a non-increasing quantity)
    fl = [float(r.upper()) for r in res]
    for i in range(1, nb):
        fl[i] = min(fl[i], fl[i - 1])
    return [math.nextafter(v, math.inf) for v in fl], nfb

def run(k, om_lo=OM_LO, om_hi=OM_HI, NT=128, nsub=None, ratio=1.02):
    t0 = time.time()
    if nsub is None:
        nsub = max(1, int(math.ceil(k*(om_hi - om_lo)/0.004)))    # mu pieces of width <= 0.004
    edges = [om_lo + (om_hi - om_lo)*i/nsub for i in range(nsub + 1)]
    th_e = [math.pi*i/NT for i in range(NT + 1)]
    # theta edges as arb: use exact pi*i/NT enclosures (widen outward)
    out = []
    nfb_tot = 0
    for j in range(NT):
        thl = float((PI*j/NT).lower()); thh = float((PI*(j + 1)/NT).upper())
        best = None
        for s in range(nsub):
            mul = float((arb(k)*arb(edges[s])).lower()); muh = float((arb(k)*arb(edges[s + 1])).upper())
            v, nfb = hb2(thl, thh, mul, muh, ratio=ratio); nfb_tot += nfb
            best = v if best is None else [max(x, y) for x, y in zip(best, v)]
        out.append(best)
        if j % 16 == 0:
            print(f"  k={k} th-cell {j}/{NT} h0={math.sqrt(best[0]):.5f} t={time.time()-t0:.0f}s fb={nfb_tot}", flush=True)
    res = dict(k=k, Om=[om_lo, om_hi], NT=NT, bs=BS, h2=out, nsub=nsub, ratio=ratio, nfallback=nfb_tot, time=time.time() - t0)
    json.dump(res, open(os.path.join(OUT, f'half_k{k}.json'), 'w'))
    return res

if __name__ == "__main__":
    k = int(sys.argv[1])
    lo = float(sys.argv[2]) if len(sys.argv) > 2 else OM_LO
    hi = float(sys.argv[3]) if len(sys.argv) > 3 else OM_HI
    NT = int(sys.argv[4]) if len(sys.argv) > 4 else 128
    r = run(k, lo, hi, NT)
    print(json.dumps(dict(k=k, h0_max=max(math.sqrt(v[0]) for v in r['h2']), time=r['time'], nfallback=r['nfallback'])))
