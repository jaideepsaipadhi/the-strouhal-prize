"""318: sharpenings of 315 item 5 (T = a_U + sup_{x>=R0}|w_A| <= kappa c_N A1^2 + E').
 (b) Poisson-weighted h on the strip: sup_D|h| (max principle) is replaced, at strip points, by the
     Poisson integral of the arc data; |w_R| on the arc at angle th is <= m(delta), delta = R0(1-cos th)
     (rearrangement in y' -> value at (R0-delta, 0); kernels decrease leftward), m = min(corner C_U, pure-S2(delta)).
     For z = (x, y), x >= R0: harmonic measure of a symmetric arc is max on the axis (rearrangement on the circle)
     and decreasing in |z| (inversion -> interior radius R0/|z|), so P_z[m] <= H(x) := sum_k m_k omega_k(x, 0).
     kappa_b = 2 C_U + max_x [S(x) + H(x)]   (U side unchanged: near the corner h ~ C_U).
 (a) BETA env: weight e^{-BETA (x'-R0)} on the w_R majorant rows (decaying-row hypothesis N0(x') <= N0 e^{-2 g1 (x'-R0)};
     IND, not a proved row). BETA = 0 reproduces 315.
usage: BETA=0 python3 sh318.py [consts|verdict]
"""
import sys, os, json, math, time, bisect
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'a315'))
import au315 as A
from flint import arb
BETA = float(os.environ.get('BETA', '0')); B = arb(os.environ.get('BETA', '0'))
CJ = os.path.join(HERE, f'sh318_beta{BETA:g}.json')
R0 = A.R0; PI = A.PI

if BETA > 0:   # weighted Lemma W pieces (cell-wise constant upper weight at the cell's smallest x')
    def s2_side(x1, x2, ell, side):
        t, Tt = A.TB['t'], A.TB['Tt']; It = 2*Tt[0]; tot = arb(0)
        if side > 0: amax = A.XMAX; base = x2
        else:
            amax = x1 - R0; base = x1
            if amax <= ell: return tot
        a = ell
        while a < amax:
            Xn = base + side*a
            rg = 1.05 if a <= 20*math.sqrt(2/65*max(Xn, R0)) else 1.3
            b = min(a*rg, amax)
            Xlo, Xhi = (base + a, base + b) if side > 0 else (base - b, base - a)
            Xlo_a, Xhi_a, Aa, Bb = arb(Xlo), arb(Xhi), arb(a), arb(b)
            c = (A.NU*Xhi_a).sqrt(); pref = (-B*(Xlo_a - R0)).exp()/Xlo_a.sqrt()
            if rg == 1.05:
                s = arb(0); prev = arb(0); dX = Bb - Aa
                for j in range(1, len(A.ETAS)):
                    cur = (c*A.ETAS[j]/Aa).atan(); s += t[A.idx(A.ETAS[j-1])]*(cur - prev); prev = cur
                s = 2*dX*s/Aa + c*2*Tt[A.idx(A.EJ)]*(1/Aa - 1/Bb)
            else: s = c*It*(1/Aa - 1/Bb)
            tot += pref*s; a = b
        if side > 0: tot += A.NU.sqrt()*It/arb(A.XMAX)
        return tot
    A.s2_side = s2_side
    _S1 = A.S1
    def S1(x1, x2, ell, onesided): return (-B*(arb(max(R0, x1 - ell)) - R0)).exp()*_S1(x1, x2, ell, onesided)
    A.S1 = S1
    # far bound (x >= XF): keep 315's unweighted analytic bound (valid, weight <= 1)

def consts():
    if BETA == 0:
        C = json.load(open(A.CJ)); return C
    from multiprocessing import Pool
    with Pool(int(os.environ.get('NPROC', 2))) as P: res = dict(P.map(A.one_ell, A.ELLS))
    C = json.load(open(A.CJ)); C['wake'] = {str(k): v for k, v in res.items()}; C['BETA'] = BETA
    json.dump(C, open(CJ, 'w'), indent=1); return C

def arc_profile(CU_rho, RHO):
    """cells th_k; m_k = upper bound of |w_R| (units N0R) on arc cell [th_{k-1}, th_k] (both signs)."""
    A.TB = A.build_tables()
    ths = [0.0]; th = 2e-4
    while th < math.pi: ths.append(th); th = th*1.08
    ths.append(math.pi); m = []
    for k in range(1, len(ths)):
        d = R0*(1 - math.cos(ths[k-1]))
        v = CU_rho
        if d > 0.05: v = min(v, A.up(A.s2_side(R0 - d, R0 - d, d, +1)/(2*PI)))
        for l in A.ELLS + [0.25, 0.75, 1.5, 3.0]:   # S1 = [R0, R0 - d + l] (corner one-sided S1 formula is an upper bound left of R0)
            if l > d: v = min(v, A.up(A.S2(R0 - d, R0 - d, l) + RHO*A.S1(R0 - d, R0 - d, l, True)))
        m.append(v)
    for k in range(1, len(m)): m[k] = min(m[k], m[k-1])     # monotone envelope (still an upper bound)
    return ths, m

def omega(x, al):   # harmonic measure from (x,0), x > R0, of the arc |th| <= al of the circle r = R0 (exterior)
    if al >= math.pi: return arb(1)
    s = arb(R0)/arb(x); return 2/PI*((1 + s)/(1 - s)*(arb(al)/2).tan()).atan()

def H(x, ths, m):
    if x <= R0: return m[0]
    tot = arb(0); prev = arb(0)
    for k in range(1, len(ths)):
        cur = omega(x, ths[k]); tot += m[k-1]*(cur - prev); prev = cur
    return A.up(tot)

def kappa_b(C, rho, log=print):
    CU = A.best(C, 'U', rho); CS = A.best(C, 'S', rho)
    ths, m = arc_profile(CU[0], rho)
    W = C['wake']; L = {l: v['leaves'] for l, v in W.items()}
    brk = sorted({b for lv in L.values() for c in lv for b in c[:2]}); st = {l: [c[0] for c in lv] for l, lv in L.items()}
    worst = None
    for a, b in zip(brk[:-1], brk[1:]):
        mid = 0.5*(a + b)
        s = min(lv[bisect.bisect_right(st[l], mid) - 1][2] + rho*lv[bisect.bisect_right(st[l], mid) - 1][3] for l, lv in L.items())
        v = s + H(a, ths, m)
        if worst is None or v > worst[0]: worst = (v, s, a, b)
    farS = min(v['far_c2'] + v['far_c1']*rho for v in W.values()); farv = farS + H(A.XF, ths, m)
    SH = max(worst, (farv, farS, A.XF, 'inf'))
    return dict(CU=CU[0], CS=CS[0], kappa315=3*CU[0] + CS[0], SH=SH[0], S_at=SH[1], x_at=SH[2:],
                kappa_b=2*CU[0] + SH[0], m_profile=[(ths[k], m[k]) for k in range(0, len(m), 6)])

if __name__ == '__main__':
    C = consts(); A1 = 0.50; Ep = 1.7e-5
    for rho in (0.5, 1.0, 1.5, 2.0):
        r = kappa_b(C, rho)
        for name, k in (('315 (beta %g)' % BETA, r['kappa315']), ('+(b) Poisson', r['kappa_b'])):
            T = k*0.97*A1*A1 + Ep
            print(f"rho {rho}  {name:16s} kappa {k:.5f}  T(cN .97) {T:.5f}  cN* (0.0633) {(0.0633-Ep)/(k*A1*A1):.4f}  (0.0911) {(0.0911-Ep)/(k*A1*A1):.4f}")
        print(f"     C_U {r['CU']:.5f} C_S {r['CS']:.5f}  max_x[S+H] {r['SH']:.5f} (S {r['S_at']:.5f} at x in {r['x_at']})")
        if rho == 1.0: print('     arc profile (th, m):', ', '.join(f'({t:.3g},{v:.4f})' for t, v in r['m_profile']))
