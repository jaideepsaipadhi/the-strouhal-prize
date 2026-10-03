"""arb259.py -- doc 259: tight m = 0 0F N_U (exterior / core) by a JOINT Galerkin of the whole Phi~-covariance.
Replaces 226 sec 2.4's S-local estimate  sqrt(TUin^2 + (TUS + TUB)^2)  by  ||V Cov^{1/2}||, where (doc 259 Lemma 259.1)
   Cov(Phi~) <=_PSD  (cU + mu^2) 1(x)1  +  2 mu^2 L min(tau,tau')  +  (mu^2/L) delta(tau - tau'),    mu = US/r1 >= sup_S U/s,
realised as three INDEPENDENT processes (const, Brownian, white) -> output Gram = Gram of the stacked output polynomials
(exact Gauss quadrature, arb LDL^T certificate) + orthogonal-data tails (Brownian: 226 tail; white: Lemma 259.2).
N_U <= sqrt(lam_G + tB^2 + tD^2) + TUtiny + EU     (TUtiny, EU exactly as arb244).
usage: LAY=ext CUT=5 [NB=120 ND=120] python3 arb259.py k1 k2 ...     (k=inf not meaningful for N_U)
       LAY=ext CUT=5 python3 arb259.py lam c1 c2 ...                   (certified lam_joint(cU) at given cU values)"""
import sys, os, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault('NG', '8')          # arb244 import builds nothing heavy; its own Galerkin is not used here
import numpy as np
import arb244 as A
from flint import arb, ctx, fmpq_poly, fmpq, arb_mat, arb_poly
NB = int(os.environ.get('NB', 120)); ND = int(os.environ.get('ND', 120))
L, s0, lR, r1 = A.L, A.s0, A.lR, A.r1
PH = A.PH; X = fmpq_poly([-1, 2])
MU = A.US/r1
def outpolys():
    qs = [('c', 0, PH)]
    for j in range(1, NB + 1): qs.append(('b', j, A.qpoly(fmpq_poly.legendre_p(j - 1)(X).integral())))
    for j in range(0, ND): qs.append(('d', j, A.qpoly(fmpq_poly.legendre_p(j)(X))))
    return qs
def gram_data(qs):
    N = max(NB, ND) + 8; nodes = [arb.legendre_p_root(N, i, weight=True) for i in range(N)]
    xs = [(1 + x)/2 for x, w in nodes]; ws = [w/2 for x, w in nodes]
    m = len(qs); V = arb_mat(N, m); VW = arb_mat(m, N)
    for j, (_, _, q) in enumerate(qs):
        assert q.degree() + 1 <= N, 'quadrature degree'
        P = arb_poly([arb(fmpq(c)) for c in q.coeffs()])
        for i, x in enumerate(xs):
            v = P(x); V[i, j] = v; VW[j, i] = v*ws[i]
    IP = VW*V
    q0 = [arb(fmpq(q(0))) for _, _, q in qs]; iq = [arb(fmpq(q.integral()(1))) for _, _, q in qs]
    return IP, q0, iq
def scales(qs, cU):
    out = []
    for kind, j, _ in qs:
        if kind == 'c': out.append((cU + MU**2).sqrt())
        elif kind == 'b': out.append((2*MU**2*L*(2*j - 1)).sqrt())
        else: out.append((MU**2/L*(2*j + 1)).sqrt())
    return out
def lam_joint(GD, qs, cU):
    IP, q0, iq = GD; m = len(qs); sc = scales(qs, cU)
    a = [s0*q0[i] + L*iq[i] for i in range(m)]
    Am = [[sc[i]*sc[j]*(s0*q0[i]*q0[j] + L*IP[i, j] - a[i]*a[j]*A.IlR)/(L*L) for j in range(i + 1)] for i in range(m)]
    Af = np.zeros((m, m))
    for i in range(m):
        for j in range(i + 1): Af[i, j] = Af[j, i] = float(Am[i][j].mid())
    lf = np.linalg.eigvalsh(Af)[-1]; p0 = ctx.prec; ok = False
    for rel, pr in ((1e-9, 200), (1e-7, 400), (1e-5, 600)):
        gam = arb(lf*(1 + rel) + 1e-12); ctx.prec = pr
        full = [[Am[i][j] for j in range(i + 1)] for i in range(m)]
        M = [[(gam if i == j else 0) - full[i][j] for j in range(i + 1)] for i in range(m)]
        ok = True
        for k in range(m):
            d = M[k][k]
            if not d > 0: ok = False; break
            for i in range(k + 1, m):
                f = M[i][k]/d; Mi = M[i]
                for j in range(k + 1, i + 1): Mi[j] -= f*M[j][k]
        if ok: break
    ctx.prec = p0
    if not ok: raise RuntimeError('LDL certificate failed')
    return gam, lf, rel
# ---- tails (orthogonal data, added in quadrature to lam)
def tails():
    tB = A.TAILC*(2*MU**2).sqrt()/(2*NB - 1)                      # 226 sec 2.1 tail with beta = 2 mu^2
    eps = arb(1)/(2*ND - 1)                                        # ||int_0^tau g|| <= eps ||g||, g ⟂ P_{<ND}  (226 Legendre bound)
    PH1, PH2 = A.PH1, A.PH2
    sph1 = A._supabs(PH1); nph2 = A._int01(PH2*PH2).sqrt()
    qn = 2*A.SPH + (sph1 + nph2)*eps; q0n = nph2*eps              # ||q_perp||_{dtau}, |q_perp(0)| per unit ||Phi~||
    tD = (MU/L.sqrt())*(s0*q0n**2 + L*qn**2).sqrt()/L
    return tB, tD
def cross(qs, cU):
    """c = sup |<T_G a, T_Dtail b>|_out  (doc 259 Lemma 259.3): b ⟂ P_{<ND} kills q_b(0), int q_b; what is left is
       (mu/L^{3/2}) ||Pi_{>=ND}(2 ph q + ph' int_0^tau q)||; exact in fmpq, then c^2 <= (mu^2/L^3) ||H||_F."""
    assert ND >= 8
    Pl = [fmpq_poly.legendre_p(j)(X) for j in range(ND)]
    PH1 = A.PH1; rows = []
    def ip(p, q): F = (p*q).integral(); return F(1) - F(0)
    sc = scales(qs, cU)
    for i, (kind, j, q) in enumerate(qs):
        w = 2*PH*q + PH1*q.integral()
        if w.degree() < ND: continue
        coef = [ip(w, Pl[l])*(2*l + 1) for l in range(ND)]
        rows.append((i, w, coef))
    H = {}
    for a_, (i, wi, ci) in enumerate(rows):
        for b_, (j, wj, cj) in enumerate(rows[:a_ + 1]):
            v = ip(wi, wj) - sum(ci[l]*cj[l]/(2*l + 1) for l in range(ND))
            H[(a_, b_)] = sc[i]*sc[j]*arb(fmpq(v.p, v.q)) if hasattr(v, 'p') else sc[i]*sc[j]*arb(v)
    fro2 = sum(((2 if a_ != b_ else 1)*v*v for (a_, b_), v in H.items()), arb(0))
    return (MU**2/L**3*fro2.sqrt()).sqrt(), len(rows)
def extras(k):
    B = A.bessel_block(arb(k)); al = abs(B['lam']); sq = (2*A.nu*al).sqrt()
    ydout = B['ak']*B['SUP0'] + B['SUP']/r1
    TUtiny = A.V1*A.Uf*(ydout + B['SUP']/r1)*((A.R*A.R - r1*r1)/2).sqrt()
    EU = A.Uf*(2*A.CA + A.nu*((2*A.CC2 + A.CLP) + A.CDL*A.PSIW)/sq)
    return TUtiny, EU
if __name__ == '__main__':
    t0 = time.time(); ctx.prec = 4*max(NB, ND) + 256
    qs = outpolys(); GD = gram_data(qs); tB, tD = tails()
    print(f"# arb259 LAY={A.LAY} CUT={A.CUT} NB={NB} ND={ND} mu={float(MU.mid()):.5f} US={float(A.US.mid()):.4f} Uf={float(A.Uf.mid()):.4f}"
          f" tB={float(tB.upper()):.4g} tD={float(tD.upper()):.4g} setup {time.time()-t0:.1f}s", flush=True)
    args = sys.argv[1:]
    if args and args[0] == 'lam':
        for c in args[1:]:
            t1 = time.time(); gam, lf, rel = lam_joint(GD, qs, arb(c)); cc, nr = cross(qs, arb(c))
            T0 = ((gam + tD**2)/2 + (((gam - tD**2)/2)**2 + cc*cc).sqrt()).sqrt() + tB
            print(f"cU={c} T0<={T0.upper().str(6)} (Gal {math.sqrt(lf):.5f}, cert rel {rel}) [{time.time()-t1:.1f}s]", flush=True)
        sys.exit()
    GD8 = A.galerkin_data(8); p0 = ctx.prec
    for k in args:
        t1 = time.time(); bp = 640
        while True:     # cU, TUtiny, EU at this k exactly as arb244 (precision escalation as arb244)
            ctx.prec = bp; r = A.bounds(k, GD8, 8); TUt, EU = extras(k)
            if (r['NU'].is_finite() and TUt.is_finite() and EU.is_finite()) or bp > 5000: break
            bp *= 2
        cU = arb(r['cU'].upper()); old = r['NU']; ctx.prec = p0
        gam, lf, rel = lam_joint(GD, qs, cU)
        c, nr = cross(qs, cU); lam2 = (gam + tD**2)/2 + (((gam - tD**2)/2)**2 + c*c).sqrt()
        T0 = lam2.sqrt() + tB; NU = T0 + TUt + EU
        print(f"k={k} NU<={NU.upper().str(6)} (arb244 {old.upper().str(6)}) | T0<={T0.upper().str(6)} Gal={math.sqrt(lf):.5f} "
              f"cU={float(cU.mid()):.5f} TUtiny={float(TUt.upper()):.3g} EU={float(EU.upper()):.4f} cert={rel} c={float(c.upper()):.4f}({nr} rows) [{time.time()-t1:.1f}s]", flush=True)
