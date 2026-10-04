"""145 / gamma_Sigma certificate -- STAGE A (arb, per element, m-independent).  See 145_GAMMA_SIGMA.md.

Element e = [c-h, c+h] of gal_basis.RadialBasis.from_layout('doc80') (nodes dyadic => exact rationals),
xi in [-1,1], r = c + h xi, gamma = c/h, u = gamma + xi, theta = r d/dr = u d/dxi.
Per psi-mode m the level-2 energy (||Delta u||^2 / 2pi) is EXACTLY
   a_e(x,y) = h c^-5 int w(xi) [ ((theta-2)q_x)((theta-2)q_y) + m^2 q_x q_y ] dxi,
   q_x = (theta^2 - m^2) x,  w = (1+xi/gamma)^-5,
(L = r^-2 (theta^2 - m^2), d/dr (r^-2 q) = r^-3 (theta-2) q).  Expanding in m^2:
   a_e = A0 + m^2 A1 + m^4 A2 + m^6 A3 with
   A0 = <T0,T0>, A1 = <T2,T2> - <T0,T1> - <T1,T0>, A2 = <T1,T1> - <T2,I> - <I,T2>, A3 = <I,I>,
   T0 = theta^3 - 2 theta^2 = u^3 D^3 + u^2 D^2 - u D,  T1 = theta - 2 = u D - 2,  T2 = theta^2 = u^2 D^2 + u D.
We replace w by its Taylor polynomial tau_J (degree J in xi): |w - tau_J| <= eta w on [-1,1], hence
(1-eta) a <= a~ <= (1+eta) a as quadratic forms (integrand bracket >= 0 on the diagonal).  All a~ integrals are
polynomial and Gauss-Legendre with Q = K+J+4 arb nodes is EXACT; only arb radii remain.

Local basis (column order): 0..5 quintic Hermite (left q=0,1,2, right q=0,1,2), scaled exactly as gal_basis
((h_full/2)^q / hnode^q), then bubbles B_n = I^3 P_{n+3} (I = antiderivative from -1), n = 0..K+J.
  n <= p-6          : J bubbles (same span as gal_basis' Jacobi bubbles: (1-xi^2)^3 P_{p-6})
  p-5 <= n <= K-6   : T_N  (span = {t in H0^3 cap P_K : t _|_ P_{p-6}}, basis-independent)
  n >= K-5          : T_inf (only the cross block a~(x, B_n), x in X = first K+1 columns, is stored;
                       it vanishes identically for n > K+J, see 145 Lemma 3).
Output npz: A{k} (K+1)^2 and C{k} (K+1)x(J+6), mid + rad (rad = rigorous upper bound on |exact - mid|),
plus meta (gamma, h, c, eta, ...).
Usage: python3 gsc_elem.py E N [J] [outdir]"""
import sys, os, time
import numpy as np
from fractions import Fraction as Fr
from math import comb
from flint import arb, arb_mat, fmpq, ctx
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'gal'))
from gal_basis import RadialBasis

PREC = 256

def layout():
    b = RadialBasis.from_layout('doc80')
    el = [(Fr(a), Fr(bb)) for a, bb in b.elems]
    for (a, bb), (fa, fb) in zip(b.elems, el):
        assert float(fa) == a and float(fb) == bb
    return el, list(b.p), [Fr(x) for x in b.hnode]

def leg_from_mono(mono):
    n = len(mono); out = [Fr(0)]*n; cur = [Fr(1)] + [Fr(0)]*(n-1)
    for k in range(n):
        for j in range(n): out[j] += mono[k]*cur[j]
        nxt = [Fr(0)]*n
        for j in range(n):
            if cur[j] == 0: continue
            if j+1 < n: nxt[j+1] += cur[j]*Fr(j+1, 2*j+1)
            if j >= 1: nxt[j-1] += cur[j]*Fr(j, 2*j+1)
        cur = nxt
    return out

def hermite_mono():
    """columns 3s+q: monomial coeffs of H_{s,q}, d^q'/dxi^q' H_{s,q}(node s) = delta_{qq'} (exact)."""
    import sympy as sp
    A = sp.zeros(6, 6)
    for s_, x in enumerate((-1, 1)):
        for q in range(3):
            for k in range(q, 6):
                A[3*s_+q, k] = sp.Integer(sp.prod(range(k-q+1, k+1))) * x**(k-q)
    C = A.inv()
    return [[Fr(int(sp.fraction(C[k, col])[0]), int(sp.fraction(C[k, col])[1])) for k in range(6)] for col in range(6)]

def integ(v):
    assert v[0] == 0
    out = [Fr(0)]*(len(v)+1)
    for k in range(1, len(v)):
        if v[k] == 0: continue
        out[k+1] += v[k]/(2*k+1); out[k-1] -= v[k]/(2*k+1)
    return out

def bubble(n):
    v = [Fr(0)]*(n+4); v[n+3] = Fr(1)
    for _ in range(3): v = integ(v)
    return v[:n+7]

def A_(x): return arb(fmpq(x.numerator, x.denominator))

def gegen_vals(xs, nmax, d):
    """Q x (nmax+1): P_n^{(d)}(x_q) = (2d-1)!! C^{(d+1/2)}_{n-d}(x_q)."""
    dfac = arb(1)
    for j in range(1, 2*d, 2): dfac *= j
    al = arb(2*d+1)/2
    out = []
    for x in xs:
        row = [arb(0)]*(nmax+1)
        if d <= nmax:
            C0 = arb(1); row[d] = dfac*C0
            if d+1 <= nmax:
                C1 = 2*al*x; row[d+1] = dfac*C1
                for k in range(2, nmax-d+1):
                    C2 = (2*x*(k+al-1)*C1 - (k+2*al-2)*C0)/k
                    row[d+k] = dfac*C2; C0, C1 = C1, C2
        out.append(row)
    return arb_mat(out)

def taylor_eta(gam, J):
    """tau_J = sum_{k<=J} C(k+4,4)(-xi/gam)^k; eta >= sup|w-tau|/w on [-1,1] (rigorous, exact rationals)."""
    tail = Fr(0); term = Fr(comb(J+5, 4))/gam**(J+1); k = J+1
    # geometric majorant: ratio C(k+5,4)/C(k+4,4)/gam = (k+5)/(k+1)/gam <= (J+6)/(J+2)/gam
    qr = Fr(J+6, J+2)/gam
    assert qr < 1
    tail = term/(1-qr)
    return tail*(1+1/gam)**5

def run(E, N, J=24, outdir=None):
    ctx.prec = PREC
    t0 = time.time()
    el, P, hn = layout()
    a, b = el[E]; p = P[E]; K = p + N
    c = (a+b)/2; h = (b-a)/2; gam = c/h; hfull = b-a
    Q = K + J + 4
    nb = 6 + (K+J+1); deg = K+J+6
    # exact Legendre coefficient rows
    H = hermite_mono(); rows = []
    for col in range(6):
        side, q = divmod(col, 3)
        sc = (hfull/2)**q/hn[E+side]**q
        v = [x*sc for x in leg_from_mono(H[col])]
        rows.append(v + [Fr(0)]*(deg+1-6))
    for n in range(K+J+1):
        bb = bubble(n); rows.append(bb + [Fr(0)]*(deg+1-len(bb)))
    assert len(rows) == nb
    CbT = arb_mat([[A_(v) for v in r] for r in rows]).transpose()        # (deg+1) x nb
    xw = [arb.legendre_p_root(Q, i, weight=True) for i in range(Q)]
    xs = [x for x, _ in xw]; ws = [w for _, w in xw]
    V = [gegen_vals(xs, deg, d)*CbT for d in range(4)]                     # Q x nb each
    g = A_(gam); fac = A_(h)/A_(c)**5
    coefs = [Fr(comb(k+4, 4))*(-1)**k/gam**k for k in range(J+1)]
    om = []
    for q in range(Q):
        tq = arb(0); xp = arb(1)
        for k in range(J+1):
            tq += A_(coefs[k])*xp; xp *= xs[q]
        om.append(fac*ws[q]*tq)
    us = [g + x for x in xs]
    L = [V[d].tolist() for d in range(4)]
    I0 = []; T0 = []; T1 = []; T2 = []
    for q in range(Q):
        u = us[q]; u2 = u*u; u3 = u2*u; o = om[q]
        v0, v1, v2, v3 = L[0][q], L[1][q], L[2][q], L[3][q]
        I0.append([v0[j] for j in range(nb)])
        T1.append([u*v1[j] - 2*v0[j] for j in range(nb)])
        T2.append([u2*v2[j] + u*v1[j] for j in range(nb)])
        T0.append([u3*v3[j] + u2*v2[j] - u*v1[j] for j in range(nb)])
    I0, T0, T1, T2 = [arb_mat(M) for M in (I0, T0, T1, T2)]
    # weighted copies (rows scaled by om)
    def wrows(M):
        Lm = M.tolist(); return arb_mat([[om[q]*x for x in Lm[q]] for q in range(Q)])
    wI0, wT0, wT1, wT2 = [wrows(M) for M in (I0, T0, T1, T2)]
    X = K+1
    def blk(Mt, Mw):   # Mt^T * diag(om) * Mw  restricted to rows X, all cols
        return Mt.transpose()*Mw
    G = {}
    for nm, (P1, P2) in {'00': (T0, wT0), '22': (T2, wT2), '01': (T0, wT1), '10': (T1, wT0),
                          '11': (T1, wT1), '2I': (T2, wI0), 'I2': (I0, wT2), 'II': (I0, wI0)}.items():
        G[nm] = blk(P1, P2)
    Ak = [G['00'], G['22'] - G['01'] - G['10'], G['11'] - G['2I'] - G['I2'], G['II']]
    out = dict(E=E, a=float(a), b=float(b), c=float(c), h=float(h), gam=float(gam), p=p, K=K, J=J, Q=Q, N=N,
               eta=float(taylor_eta(gam, J))*(1+1e-12), hfull=float(hfull))
    # lower bound on gamma - 1 (float rounding safe)
    out['gam_m1_lo'] = float(gam-1)*(1-1e-15)
    # U-basis support (m = 0): the local constant 1 = H_{L,0} + H_{R,0} (exact; value fns carry scale 1).
    # Its rows are formed in arb before rounding: vs X, vs T_inf, and <1,1>.
    for k in range(4):
        Lk = Ak[k].tolist()
        row = [Lk[0][j] + Lk[3][j] for j in range(nb)]
        oo = row[0] + row[3]
        rm = np.array([float(x.mid()) for x in row])
        rr = np.array([float(x.rad()) for x in row])*(1+1e-12) + np.abs(rm)*2.3e-16 + 1e-300
        out['O%d' % k] = rm[:X]; out['O%d_rad' % k] = rr[:X]
        out['OC%d' % k] = rm[K-5+6:]; out['OC%d_rad' % k] = rr[K-5+6:]
        out['OO%d' % k] = float(oo.mid())
        out['OO%d_rad' % k] = float(oo.rad())*(1+1e-12) + abs(float(oo.mid()))*2.3e-16 + 1e-300
    for k in range(4):
        Lk = Ak[k].tolist()
        mid =np.array([[float(Lk[i][j].mid()) for j in range(nb)] for i in range(X)])
        rad = np.array([[float(Lk[i][j].rad()) for j in range(nb)] for i in range(X)])
        rad = rad*(1+1e-12) + np.abs(mid)*2.3e-16 + 1e-300
        out['A%d' % k] = mid[:, :X]; out['A%d_rad' % k] = rad[:, :X]
        out['C%d' % k] = mid[:, K-5+6:]; out['C%d_rad' % k] = rad[:, K-5+6:]
    # sanity: symmetry of A (exact arithmetic => mids agree within radii)
    for k in range(4):
        d = np.abs(out['A%d' % k] - out['A%d' % k].T) - out['A%d_rad' % k] - out['A%d_rad' % k].T
        assert np.all(d <= 1e-300 + 4.5e-16*np.abs(out['A%d' % k])), (k, d.max())
    out['time'] = time.time() - t0
    outdir = outdir or os.path.join(HERE, '..', 'cert', 'gsc')
    os.makedirs(outdir, exist_ok=True)
    fn = os.path.join(outdir, 'elem_%02d_N%d_J%d.npz' % (E, N, J))
    np.savez_compressed(fn, **out)
    print('element %2d [%.6g,%.6g] p=%d K=%d Q=%d nb=%d gam=%.3f eta=%.1e  %.1f s' %
          (E, float(a), float(b), p, K, Q, nb, float(gam), out['eta'], time.time()-t0), flush=True)
    return fn

if __name__ == '__main__':
    E = int(sys.argv[1]); N = int(sys.argv[2])
    J = int(sys.argv[3]) if len(sys.argv) > 3 else 24
    run(E, N, J, sys.argv[4] if len(sys.argv) > 4 else None)
