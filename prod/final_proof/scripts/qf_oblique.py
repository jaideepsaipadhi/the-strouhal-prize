"""80 part (2): physical principal angle sin^2 angle(J, T_B) in the level-2 energy ||Delta u||,
per psi-mode m, on the REAL 15-element layout (61/71) and on candidate re-layouts.
Model (54 §1.2 bookkeeping, ring-variable M_e):
  element e, m <= M_e : J = bubbles deg <= p_e ; T = bubbles deg in (p_e, p_e+Lt]
  element e, m >  M_e : J = none           ; T = all bubbles deg <= p_e+Lt   (truncated)
  interior node i     : 3 C^2 quintic-Hermite nodal fns in J iff m <= max(M_left, M_right), else T
  r=1 : psi=psi'=0, psi'' nodal fn (J iff m <= M_0);  r=100 : psi=psi'=psi''=0.
Global sin^2 = sigma_min((I-P_J) Q_T)^2 ; per-element binder: same with T restricted to fns
touching element e.  T truncated: sin is NOT a bound in either direction; convergence in Lt shown.
Float, INDICATIVE.  Usage: python3 qf_oblique.py [layout ...]"""
import numpy as np, sys, time
from numpy.polynomial import legendre as L
from scipy.special import eval_jacobi
from qf_common import *
from a2_angle import hermite_node_polys
NQ = 240
NODE_RULE = "max"
xq, wq = L.leggauss(NQ)
_bub = {}
def bub(n):
    if n not in _bub:
        x = np.cos(np.pi*(np.arange(n+7)+0.5)/(n+7))
        c = L.legfit(x, (1-x**2)**3*eval_jacobi(n, 3, 3, x), n+6)
        _bub[n] = c/np.max(np.abs(c))
    return _bub[n]
_val = {}
def vals(c_key, c):
    if c_key not in _val:
        _val[c_key] = [L.legval(xq, L.legder(c, j) if j else c) for j in range(4)]
    return _val[c_key]
def erow(key, c, a, b, m, scale=1.0):
    h = (b-a)/2; cc = (a+b)/2; r = cc + h*xq
    P = [scale*v for v in vals(key, c)]; f0, f1, f2, f3 = P[0], P[1]/h, P[2]/h**2, P[3]/h**3
    Lp = f2 + f1/r - m*m*f0/r**2
    dLp = f3 + f2/r - f1/r**2 - m*m*f1/r**2 + 2*m*m*f0/r**3
    sw = np.sqrt(wq*r*h)
    return np.concatenate([dLp*sw, (m/r)*Lp*sw])

def angles(edges, P, M, m, Lt):
    els = list(zip(edges[:-1], edges[1:])); ne = len(els); nr = 2*NQ
    H = hermite_node_polys()
    J, T, Towner = [], [], []
    def put(pieces):
        v = np.zeros(ne*nr)
        for e, pc in pieces.items():
            key, c = pc[0], pc[1]; sc = pc[2] if len(pc) > 2 else 1.0
            v[e*nr:(e+1)*nr] = erow(key, c, *els[e], m, sc)
        return v
    for e in range(ne):
        p = P[e]
        lo = max(p-5, 0) if m <= M[e] else 0
        for n in range(0, lo):
            J.append(put({e: (('b', n), bub(n))}))
        for n in range(lo, max(p-5, 0)+Lt):
            T.append(put({e: (('b', n), bub(n))})); Towner.append({e})
    for i in range(1, ne):
        hl = (els[i-1][1]-els[i-1][0])/2; hr = (els[i][1]-els[i][0])/2
        inJ = m <= (min(M[i-1], M[i]) if NODE_RULE == "min" else max(M[i-1], M[i]))
        for j in range(3):
            v = put({i-1: (('h', 1, j), H[(1, j)], hl**j), i: (('h', 0, j), H[(0, j)], hr**j)})
            (J if inJ else T).append(v)
            if not inJ: Towner.append({i-1, i})
    h0 = (els[0][1]-els[0][0])/2
    v = put({0: (('h', 0, 2), H[(0, 2)], h0**2)})
    if m <= M[0]: J.append(v)
    else: T.append(v); Towner.append({0})
    AJ = np.array(J).T; AJ = AJ/np.linalg.norm(AJ, axis=0)
    AT = np.array(T).T; AT = AT/np.linalg.norm(AT, axis=0)
    QJ, RJ = np.linalg.qr(AJ)
    dJ = np.abs(np.diag(RJ)); QJ = QJ[:, dJ > 1e-12*dJ.max()]
    def smin2(B):
        Q, R = np.linalg.qr(B); d = np.abs(np.diag(R)); Q = Q[:, d > 1e-12*d.max()]
        Rb = Q - QJ @ (QJ.T @ Q)
        return np.linalg.svd(Rb, compute_uv=False)[-1]**2
    g = smin2(AT)
    per = []
    for e in range(ne):
        idx = [i for i, o in enumerate(Towner) if e in o]
        per.append(smin2(AT[:, idx]) if idx else 1.0)
    return g, per

def Lam_r(p, h):   # 61: Lambda_r >= p/(C_P h); C_P by p (61 headline, conservative)
    CP = 1.3991 if p < 12 else 1.1475 if p < 16 else 1.0686 if p < 24 else 1.0114 if p < 32 else 0.9906 if p < 48 else 0.9759 if p < 64 else 0.9716
    return p/(CP*h)

PTAB = [8, 12, 16, 24, 32, 48, 64]            # 61 P1 certified degrees
MU_STAR = 1.3
def tgt(r_mid):    # 71 / a6 zone targets (radial Lambda target, and M_e = ceil(b_e*target))
    return 175.30 if r_mid < 1.5 else 36.01 if r_mid < 4 else 17.64 if r_mid < 28 else 6.03
def design(edges, mu=MU_STAR, pmin=None):
    """smallest tabulated p_e with Lam_r >= max(target_e, Mhat_e/(mu a_e)),
    M_e = ceil(b_e target_e), Mhat_e = max(M_{e-1}, M_e, M_{e+1})."""
    els = list(zip(edges[:-1], edges[1:])); T = [tgt((a+b)/2) for a, b in els]
    M = ring_M(edges, T); P = []
    for i, (a, b) in enumerate(els):
        Mh = max(M[max(i-1, 0):i+2]); need = max(T[i], Mh/(mu*a)); h = (b-a)/2
        p = next((q for q in PTAB if Lam_r(q, h) >= need), None)
        if p is None:
            p = int(np.ceil(need*h*0.9716))          # beyond 64: UNCERTIFIED (61 P1 extension)
        if pmin: p = max(p, pmin[i])
        P.append(p)
    return edges, P, M
LAYOUTS = {}
def add(name, edges, P, target, Mglob=None):
    M = ring_M(edges, target) if Mglob is None else [min(Mglob, x) if i == 0 else Mglob for i, x in enumerate(ring_M(edges, target))]
    LAYOUTS[name] = (edges, P, M)
add("L0_as71_ring", EDGES, P_71, TARGET)
add("L0g_as71_globalM", EDGES, P_71, TARGET, Mglob=603)
# minimal fix of [4,12] only: 4,6,9,12, p by the mu rule, rest as 71
E1 = [1, 1.5, 2.5, 4, 6, 9, 12] + list(range(20, 101, 8))
d = design(E1); P1 = P_71[:3] + d[1][3:6] + P_71[4:]
LAYOUTS["L1_split_4_6_9_12"] = (E1, P1, d[2])
# recommended full layout: graded buffers after every target drop, geometric [4,28] (q~1.25)
EREC = [1, 1.5, 1.7, 2.1, 2.8, 4, 5, 6.25, 7.8, 9.75, 12.2, 15.25, 19, 23.5, 28, 32] + list(range(40, 97, 8)) + [100]
LAYOUTS["LREC"] = design(EREC)

if __name__ == "__main__":
    t0 = time.time()
    names = sys.argv[1:] or list(LAYOUTS)
    for name in names:
        edges, P, M = LAYOUTS[name]
        els = list(zip(edges[:-1], edges[1:]))
        print("\n## layout", name)
        print("# e  [a,b]  p  M_e  Lam_r(61)  mu=M_e/(a Lam_r)")
        for (a, b), p, Me in zip(els, P, M):
            i = els.index((a, b)); Mh = max(M[max(i-1,0):i+2]); print("   [%6.2f,%6.2f] p=%3d M=%4d Mhat=%4d Lam_r=%7.2f mu=%.2f muhat=%.2f" % (a, b, p, Me, Mh, Lam_r(p, (b-a)/2), Me/(a*Lam_r(p, (b-a)/2)), Mh/(a*Lam_r(p, (b-a)/2))))
        ms = sorted(set([0] + list(M) + [max(M[max(i-1,0):i+2]) for i in range(len(M))]))
        worst = (9, None, None); pe = [9.0]*len(els); pm = [None]*len(els)
        for m in ms:
            g, per = angles(edges, P, M, m, 16)
            for i, x in enumerate(per):
                if x < pe[i]: pe[i], pm[i] = x, m
            e_arg = int(np.argmin(per))
            if g < worst[0]: worst = (g, m, e_arg)
            print("m=%4d  sin2_global(Lt16)=%.4f  binder=[%g,%g] %.4f" % (m, g, *els[e_arg], per[e_arg])); sys.stdout.flush()
        g, m, e = worst
        g24, per24 = angles(edges, P, M, m, 24)
        for i, (a, b) in enumerate(els):
            print("  per-element min sin2 [%6.2f,%6.2f] = %.4f at m=%s" % (a, b, pe[i], pm[i]))
        print("# WORST m=%d sin2=%.4f (Lt=24: %.4f) binder [%g,%g]; per-element min over m at Lt16 above" % (m, g, g24, *els[e]))
        print("# time %.0f s" % (time.time()-t0)); sys.stdout.flush()
