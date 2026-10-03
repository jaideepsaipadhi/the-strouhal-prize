"""lift275.py -- doc 275 (= lift245 on arb238q). (orig) lift245.py -- doc 245: RIGOROUS k-CONTINUUM bound for the m >= 1 frozen-ring constants (arb238 machinery, any CUT).
For a k-cell [kl, kh] and every m:  N(m,k) <= M(m) + W_cell(m) + V(m,kl)  for all k in [kl, kh]:
  M k-free (arb238 main_part / tail_main);  V nonincreasing in k (arb238 visc: every term decreasing in Ok);
  W, m <= MB, finite cells: exact Bessel D(kl) (arb238 wall) + k-Lipschitz (doc 245 sec 2): dD = D(k') - D(kl) in H^2_0 solves
     (lam' - nu Lap) Lap dD = -(lam' - lam_l) Lap D(kl)  =>  ||grad dD|| <= rho ||grad D(kl)||,  ||Hess dD|| = ||Lap dD|| <= rho sqrt(Om kh/nu) ||grad D(kl)||,
     rho = 1 - kl/kh.
  W, m > MB (and last cell, all m): lifting D = e + dt with the layer width l FIXED over the cell (l = fl sqrt(nu/(Om kl))): the lifting norms
     gr2, lap, hes2 are k-free, Eh^2 = Ok gr2 + nu lap is increasing in k (take kh), Eh/sqrt(Ok) = sqrt(gr2 + nu lap/Ok)
     is decreasing (take kl).  Slips k-free.  => rigorous on the whole cell (no Bessel, no sampling).
Last cell [kN, oo): for l = fl sqrt(nu/(Om k)) every lifting term is c k^{1/4} or smaller powers (doc 245 sec 3), so
  W(k) <= W_lift(kN) (k/kN)^{1/4}; with the Lemma 225 weight sqrt(K/k): sup_{k>=kN} sqrt(kN/k) N(k) <= M + V(kN) + W_lift(kN).
usage: CUT=5 LAY=core|ext WS=D|pol python3 lift245.py k0 k1 ... kN   (cells [k_i, k_{i+1}] and [kN, oo))"""
import os, sys, time
sys.argv, KS = sys.argv[:1], [float(v) for v in sys.argv[1:]]
import arb238q as A   # doc 275: arb238 + doc-244 centered Riccati-Q enclosures (Q certified for small m at CUT=5)
from flint import arb
def lift_cell(m, kl, kh, wall):
    nu, Om = A.nu, A.Om; best = None
    c1, c2, c3 = arb(2)/15, arb(1)/105, arb(4)
    for fl in (0.5, 1, 2, 4, 8):
        l = arb(fl)*(nu/(Om*kl)).sqrt()
        if wall == 'in': rlo, rhi, sc = arb(1), 1 + l, arb(1)
        else: rlo, rhi, sc = A.R - l, A.R, 1/A.R
        E1 = sc**2*l*c1; E0 = sc**2*l**3*c2; E2 = sc**2*c3/l
        gr2 = rhi*E1 + m*m*E0/rlo
        lap = rhi*(E2.sqrt() + E1.sqrt()/rlo + m*m*E0.sqrt()/rlo**2)**2
        hes2 = lap + (1 if wall == 'in' else 0)
        Ehi = (Om*kh*gr2 + nu*lap).sqrt()                      # sup over the cell of Eh
        dgr = arb(2).sqrt()*(gr2 + nu*lap/(Om*kl)).sqrt()       # sup of sqrt2 Eh/sqrt(Ok)
        dlap = arb(2).sqrt()*Ehi/nu.sqrt()
        if wall == 'in': gw, uw = A.gsup(1.0, float(rhi.upper())), min(A.usup(1.0, float(rhi.upper())), A.gint(float(rhi.upper())))
        else: gw, uw = A.gsup(float(rlo.lower()), A.Rf), A.usup(float(rlo.lower()), A.Rf)
        cand = dict(g0=gr2.sqrt() + dgr, gg=gw*gr2.sqrt() + A.GMAX*dgr, h1=hes2.sqrt() + dlap, hU=uw*hes2.sqrt() + A.UMAX*dlap)
        if best is None or cand['hU'] < best['hU']: best = cand
    return best
U_ = A.U_
t0 = time.time(); MP = {m: A.main_part(m) for m in range(1, A.MMAX + 1)}; TL = A.tail_main(A.MMAX + 1)
print(f"# lift245 LAY={A.LAY} WS={A.WS} CUT={A.CUT} MMAX={A.MMAX}; main parts {time.time()-t0:.0f}s", flush=True)
BES = {}
_bn = A.bessel_norms
def _cap(m, k):
    B = _bn(m, k); BES[m] = B; return B      # last successful (final precision) call for this m at the current kl
A.bessel_norms = _cap
cells = [(KS[i], KS[i+1]) for i in range(len(KS) - 1)] + [(KS[-1], None)]
for kl, kh in cells:
    akl = arb(kl); akh = arb(kh) if kh else akl
    best = {}
    for m in list(range(1, A.MMAX + 1)) + ['t']:
        mp = TL if m == 't' else MP[m]; mm = A.MMAX + 1 if m == 't' else m
        vs = A.visc(mm, akl); s1, sR = mp['sl1'], mp['slR']
        if m != 't' and m <= A.MB and kh:
            w = A.wall(m, akl, mp); rho = 1 - akl/akh; hs = (A.Om*akh/A.nu).sqrt()
            B = BES[m]; dg = rho*(s1*B['1']['g0'] + sR*B['R']['g0'])
            N = dict(N0=mp['M0'] + w['W0'] + dg + vs['V0'], Ng=mp['Mg'] + w['Wg'] + A.GMAX*dg + vs['Vg'],
                     N1=mp['M1'] + w['W1'] + hs*dg + vs['V1'], NU=mp['MU'] + w['WU'] + A.UMAX*hs*dg + vs['VU'])
            for q in N:
                if q not in best or U_(N[q]) > best[q][0]: best[q] = (U_(N[q]), m)
            continue
        n1, nR = lift_cell(mm, akl, akh, 'in'), lift_cell(mm, akl, akh, 'out')
        N = dict(N0=mp['M0'] + s1*n1['g0'] + sR*nR['g0'] + vs['V0'], Ng=mp['Mg'] + s1*n1['gg'] + sR*nR['gg'] + vs['Vg'],
                 N1=mp['M1'] + s1*n1['h1'] + sR*nR['h1'] + vs['V1'], NU=mp['MU'] + s1*n1['hU'] + sR*nR['hU'] + vs['VU'])
        for q in N:
            if q not in best or U_(N[q]) > best[q][0]: best[q] = (U_(N[q]), m)
    tag = f"{kh:g}" if kh else "inf(k^1/4, value = sqrt(kN/k)-weighted sup)"
    print(f"cell={kl:g}-{tag} " + ' '.join(f"{q}<={best[q][0]:.4f}(m={best[q][1]})" for q in ('N0', 'Ng', 'N1', 'NU')), flush=True)
