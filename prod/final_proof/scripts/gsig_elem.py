"""B7b / doc 100: gamma_Sigma certification -- STAGE A (arb, per element, m-independent).

For element e = [c-h, c+h] of gal_basis.from_layout('doc80') (nodes dyadic, exact in binary), local
xi in [-1,1], r = c + h xi, s = 1/r.  Local polynomial space P_K (K = p_e + N_e) with basis
  0..5 : quintic Hermite H_{side,q}(xi) * (h/hn_node)^q   (side 0 = left node, 1 = right node)
  6..  : bubbles B_n = I^3 P_{n+3} (I = antiderivative from -1), n = 0..K-6;  B_n''' = P_{n+3}.
Bubbles n <= p-6 belong to J (gal_basis), n = p-5..K-6 to T_N, closure of n >= K-5 is T_inf.
(Span{B_n : n >= n0} closure = {t in H0^3 : t''' _|_ P_{n0+2}} = {t in H0^3: t _|_ P_{n0-1}}.)

Gauss-Legendre with Q = K + JT + 1 nodes (arb, ctx.prec = PREC), JT = Taylor degree of s^P.
Outputs (npz, float mid + rigorous radius upper bounds):
  V[k]   k=0..3   values of phi_b^(k)(xi_q)                      (Q x n)
  w, s, xi                                                         (Q)
  Rh[j]  j=0..3   rows sqrt((2n+1)/2) * sum_q w_q P_n(xi_q) g_j(xi_q), n = K-5 .. K+JT,
                  where g = h*A x = sum_j m2^j g_j is the IBP operator (gsig_symbolic.py):
                  g = sum_k gam_k(m2) h^{k-5}... see GCOEF below.
  N2[k]  k=0..3   ||phi_b^(k)||_{L2(dxi)}^2 (exact Gauss)          (n)
  Linf[k] k=0..5  l1-norm of Legendre coefficients of phi_b^(k) >= sup|phi_b^(k)|   (n)
Usage: python3 gsig_elem.py E N [JT] [outdir]   (E = element index 0..28, N = extra degrees)."""
import sys, os, time, json
import numpy as np
from fractions import Fraction as Fr
from flint import arb, arb_mat, fmpq, ctx
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
from gal_basis import RadialBasis

PREC = 320

# g = sum_{k=0}^{6} c_k x^(k),  c_k = poly_k(m2, h) * s^(5-k)   (from gsig_symbolic.py / gsig_gcoef.json)
# returned as dict j -> coefficient of m2^j (as function of h)
def gcoef(k, h):
    if k == 0: return {1: 64*h, 2: -20*h, 3: h}                   # h m2 (m2-16)(m2-4)
    if k == 1: return {0: -9, 1: -45, 2: 9}                        # 9(m2^2 - 5 m2 - 1)
    if k == 2: return {0: 9/h, 1: 21/h, 2: -3/h}                   # -3(m2^2 - 7 m2 - 3)/h
    if k == 3: return {0: -6/h**2, 1: -6/h**2}                     # -6(m2+1)/h^2
    if k == 4: return {0: 3/h**3, 1: 3/h**3}                       # 3(m2+1)/h^3
    if k == 5: return {0: -3/h**4}
    if k == 6: return {0: -1/h**5}                                 # times s^-1 = r
    raise ValueError

def layout():
    b = RadialBasis.from_layout('doc80')
    return [(Fr(a), Fr(bb)) for a, bb in b.elems], list(b.p)

def node_scales(elems):
    hs = [(b - a)/2 for a, b in elems]
    return [min(hs[max(i-1, 0):i+1]) for i in range(len(elems)+1)]

# ---- exact Legendre coefficient vectors (Fractions) ----
def leg_from_mono(mono):
    """monomial coeffs -> Legendre coeffs, exact."""
    n = len(mono); out = [Fr(0)]*n
    # x^k = sum_j a_kj P_j  via recursion x*P_j = ((j+1)P_{j+1} + j P_{j-1})/(2j+1)
    cur = [Fr(1)] + [Fr(0)]*(n-1)            # x^0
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
    import sympy as sp
    A = sp.zeros(6, 6)
    for s_, x in enumerate((-1, 1)):
        for q in range(3):
            for k in range(q, 6):
                A[3*s_+q, k] = sp.Rational(sp.prod(range(k-q+1, k+1))) * x**(k-q)
    C = A.inv()
    return [[Fr(int(sp.fraction(C[k, col])[0]), int(sp.fraction(C[k, col])[1])) for k in range(6)] for col in range(6)]

def integ(v):
    """Legendre coeffs of antiderivative from -1 (input has no P_0 component)."""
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

def basis_coeffs(K, scale_left, scale_right):
    H = hermite_mono(); rows = []
    for col in range(6):
        side, q = divmod(col, 3)
        sc = (scale_left if side == 0 else scale_right)**q
        rows.append([c*sc for c in leg_from_mono(H[col])] + [Fr(0)]*(K+1-6))
    for n in range(K-5):
        b = bubble(n); rows.append(b + [Fr(0)]*(K+1-len(b)))
    return rows

# ---- arb helpers ----
def A(x): return arb(fmpq(x.numerator, x.denominator)) if isinstance(x, Fr) else arb(x)

def gegen_vals(xs, nmax, d):
    """P_n^{(d)}(x) for n=0..nmax at points xs (arb). P_n^{(d)} = (2d-1)!! C_{n-d}^{(d+1/2)}."""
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

def to_np(M):
    L = M.tolist()
    mid = np.array([[float(x.mid()) for x in r] for r in L])
    rad = np.array([[float(x.rad())*(1+1e-12) + abs(float(x.mid()))*2.3e-16 for x in r] for r in L])
    return mid, rad

def run(E, N, JT=100, outdir=None):
    ctx.prec = PREC
    t0 = time.time()
    elems, P = layout(); hn = node_scales(elems)
    a, b = elems[E]; p = P[E]; K = p + N
    c = (a+b)/2; h = (b-a)/2
    Q = K + JT + 1
    rows = basis_coeffs(K, h/hn[E], h/hn[E+1]); n = len(rows); assert n == K+1
    Cb = arb_mat([[A(v) for v in r] for r in rows])          # n x (K+1)
    xw = [arb.legendre_p_root(Q, i, weight=True) for i in range(Q)]
    xs = [x for x, _ in xw]; ws = [w for _, w in xw]
    ca, ha = A(c), A(h)
    ss = [1/(ca + ha*x) for x in xs]
    V = []; Pds = []
    for d in range(7):
        Pd = gegen_vals(xs, K, d)                           # Q x (K+1)
        Pds.append(Pd)
        if d < 6: V.append(Pd*Cb.transpose())               # Q x n
    CbT = Cb.transpose()
    # g_j rows: G_j = [sum_k gam_kj * diag(s^(5-k)) P^(k)] Cb^T
    hf = float(h)
    Gpre = [[[arb(0)]*(K+1) for _ in range(Q)] for _ in range(4)]
    for k in range(7):
        cf = gcoef(k, ha)
        Pk = Pds[k].tolist()
        for q in range(Q):
            pw = ss[q]**(5-k) if k <= 5 else (ca + ha*xs[q])
            rowk = Pk[q]
            for j, cj in cf.items():
                f = cj*pw; tgt = Gpre[j][q]
                for l in range(k, K+1):
                    tgt[l] += f*rowk[l]
    G = [arb_mat(Gpre[j])*CbT for j in range(4)]
    Phi = gegen_vals(xs, K+JT, 0).tolist()                  # Q x (K+JT+1)
    nhi = list(range(K-5, K+JT+1))
    nrm = [(arb(2*nn+1)/2).sqrt() for nn in nhi]
    PW = arb_mat([[Phi[q][nn]*nrm[i]*ws[q] for q in range(Q)] for i, nn in enumerate(nhi)])   # nr x Q
    Rh = [PW*G[j] for j in range(4)]
    # norms
    out = dict(c=float(c), h=hf, a=float(a), b=float(b), p=p, K=K, Q=Q, JT=JT, E=E)
    wm = np.array([float(w.mid()) for w in ws]); wr = np.array([float(w.rad()) for w in ws])
    out['w'] = wm; out['w_rad'] = wr + 2.3e-16*wm
    out['s'] = np.array([float(x.mid()) for x in ss]); out['xi'] = np.array([float(x.mid()) for x in xs])
    for k in range(4):
        mv, rv = to_np(V[k]); out['V%d' % k] = mv; out['V%d_rad' % k] = rv
    for j in range(4):
        mv, rv = to_np(Rh[j]); out['R%d' % j] = mv; out['R%d_rad' % j] = rv
    # N2[k]: exact L2 norms^2 of derivatives (Gauss exact, deg <= 2K)
    for k in range(4):
        Vk = V[k]
        nn = [sum((Vk[q, bb]**2*ws[q] for q in range(Q)), arb(0)) for bb in range(n)]
        out['N2_%d' % k] = np.array([float(x.upper()) if hasattr(x, 'upper') else float(x.mid())+float(x.rad()) for x in nn])
    # Linf[k]: l1 of Legendre coeffs of phi^(k) (degree K-k, Gauss-projection exact)
    PhiW = arb_mat([[Phi[q][l]*ws[q] for q in range(Q)] for l in range(K+1)])
    for k in range(6):
        Cof = PhiW*V[k]                       # (K+1) x n  : int P_l phi^(k)
        l1 = []
        for bb in range(n):
            tot = arb(0)
            for l in range(K+1):
                tot += abs(Cof[l, bb]*(arb(2*l+1)/2))
            l1.append(float(tot.mid()) + float(tot.rad()))
        out['Linf_%d' % k] = np.array(l1)*(1+1e-12)
    out['time'] = time.time()-t0
    outdir = outdir or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'cert', 'gsig')
    os.makedirs(outdir, exist_ok=True)
    fn = os.path.join(outdir, 'elem_%02d_N%d.npz' % (E, N))
    np.savez_compressed(fn, **out)
    print('element %d [%g,%g] p=%d K=%d Q=%d n=%d  %.1f s -> %s' % (E, float(a), float(b), p, K, Q, n, time.time()-t0, fn))
    return fn

if __name__ == '__main__':
    E = int(sys.argv[1]); N = int(sys.argv[2])
    JT = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    run(E, N, JT, sys.argv[4] if len(sys.argv) > 4 else None)
