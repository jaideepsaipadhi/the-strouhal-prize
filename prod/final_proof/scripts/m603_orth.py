"""86 §4: tail = ENERGY-ORTHOGONAL complement of J (T_O = J^perp in ||grad omega||, omega = Delta psi)
instead of 80's hierarchical bubble/nodal complement T_B.  Float, INDICATIVE.
Per psi-mode m, on the same model as 80 (qf_oblique.angles: bubbles deg < p_e in J iff m <= M_e,
C^2 quintic-Hermite node fns in J iff m <= max(M_l, M_r), tail truncated at p_e+Lt).
Reports, for T in {T_B, T_O}:
  sin2  = sigma_min((I-P_J)Q_T)^2 in the energy (80's gamma_Sigma viscous factor; T_O: 1 by construction)
  rho   = min_{t in T} ||grad omega_t||^2 / sum_e tau_e^2 ||omega_t||^2_e   (tail-gap ratio; the tail lemma
          needs rho >= 1 with tau_e = the zone target of 71/80: 175.3 / 36.01 / 17.64 / 6.03)
Truncation: T_B and T_O are subsets of the true tails, so both sin2 and rho are UPPER estimates
(collapse claims safe, positive claims indicative); Lt=16 vs 24 shown.
Usage: python3 m603_orth.py   (< 3 min)"""
import numpy as np, time
import qf_oblique as q
from qf_common import EDGES, TARGET, P_71, ring_M
from a2_angle import hermite_node_polys
H = hermite_node_polys()

def lrow(key, c, a, b, m, scale=1.0):
    h = (b-a)/2; cc = (a+b)/2; r = cc + h*q.xq
    P = [scale*v for v in q.vals(key, c)]; f0, f1, f2 = P[0], P[1]/h, P[2]/h**2
    return (f2 + f1/r - m*m*f0/r**2)*np.sqrt(q.wq*r*h)

def build(edges, P, M, m, Lt, tau):
    els = list(zip(edges[:-1], edges[1:])); ne = len(els); nr = 2*q.NQ; nl = q.NQ
    J, T = [], []
    def put(pieces):
        v = np.zeros(ne*nr); w = np.zeros(ne*nl)
        for e, pc in pieces.items():
            key, c = pc[0], pc[1]; sc = pc[2] if len(pc) > 2 else 1.0
            v[e*nr:(e+1)*nr] = q.erow(key, c, *els[e], m, sc)
            w[e*nl:(e+1)*nl] = tau[e]*lrow(key, c, *els[e], m, sc)
        return np.concatenate([v, w])
    for e in range(ne):
        p = P[e]; lo = max(p-5, 0) if m <= M[e] else 0
        for n in range(0, lo): J.append(put({e: (('b', n), q.bub(n))}))
        for n in range(lo, max(p-5, 0)+Lt): T.append(put({e: (('b', n), q.bub(n))}))
    for i in range(1, ne):
        hl = (els[i-1][1]-els[i-1][0])/2; hr = (els[i][1]-els[i][0])/2
        inJ = m <= max(M[i-1], M[i])
        for j in range(3):
            v = put({i-1: (('h', 1, j), H[(1, j)], hl**j), i: (('h', 0, j), H[(0, j)], hr**j)})
            (J if inJ else T).append(v)
    h0 = (els[0][1]-els[0][0])/2
    v = put({0: (('h', 0, 2), H[(0, 2)], h0**2)}); (J if m <= M[0] else T).append(v)
    nE = ne*nr
    AJ = np.array(J).T if J else np.zeros((nE+ne*nl, 0)); AT = np.array(T).T
    return AJ[:nE], AJ[nE:], AT[:nE], AT[nE:]

def ratio(AE, AL):
    """min over span of ||AE c||^2/||AL c||^2 (AE full column rank after pruning)."""
    s = np.linalg.norm(AE, axis=0); AE = AE/s; AL = AL/s
    Q, R = np.linalg.qr(AE); d = np.abs(np.diag(R)); k = d > 1e-11*d.max()
    Q, R = Q[:, k], R[np.ix_(k, k)]
    X = np.linalg.solve(R.T, AL[:, k].T).T          # AL R^{-1}
    return 1.0/np.linalg.svd(X, compute_uv=False)[0]**2

def run(edges, P, M, m, Lt, tau):
    JE, JL, TE, TL = build(edges, P, M, m, Lt, tau)
    out = {}
    if JE.shape[1]:
        s = np.linalg.norm(JE, axis=0); JEn, JLn = JE/s, JL/s
        QJ, RJ = np.linalg.qr(JEn); d = np.abs(np.diag(RJ)); k = d > 1e-12*d.max()
        QJ = QJ[:, k]
        st = np.linalg.norm(TE, axis=0); TEn, TLn = TE/st, TL/st
        Qt, Rt = np.linalg.qr(TEn); dd = np.abs(np.diag(Rt)); kk = dd > 1e-12*dd.max()
        Rb = Qt[:, kk] - QJ @ (QJ.T @ Qt[:, kk])
        out['sin2_B'] = np.linalg.svd(Rb, compute_uv=False)[-1]**2
        # T_O = (I - P_J^E) T_B : coefficients c_T - c_J (JE^+ TE)
        C = np.linalg.lstsq(JEn[:, k], TEn, rcond=None)[0]
        OE = TEn - JEn[:, k] @ C; OL = TLn - JLn[:, k] @ C
        out['rho_O'] = ratio(OE, OL)
    else:
        out['sin2_B'] = 1.0; out['rho_O'] = ratio(TE, TL)
    out['rho_B'] = ratio(TE, TL)
    return out

def show(tag, edges, P, M, ms, tau, Lts=(16,)):
    for m in ms:
        for Lt in Lts:
            t0 = time.time(); o = run(edges, P, M, m, Lt, tau)
            print("%-28s m=%4d Lt=%2d  sin2_B=%.3e  rho_B=%.4f  rho_O=%.4f  sqrt(rho_O)=%.3f  (%.0fs)" %
                  (tag, m, Lt, o['sin2_B'], o['rho_B'], o['rho_O'], np.sqrt(o['rho_O']), time.time()-t0), flush=True)

if __name__ == "__main__":
    T0 = time.time()
    # A: clean two-element jump in the [4,28] zone, p=64 (radially over-resolved), ring M = ceil(b*17.64)
    E2 = [4.8593, 5.9031, 7.1712]; tA = [17.64, 17.64]; MA = ring_M(E2, tA)
    print("# A: elements", E2, "p=64,64 tau=17.64 ring M =", MA)
    show("A jump", E2, [64, 64], MA, [MA[0], MA[0]+1, (MA[0]+MA[1])//2, MA[1]], tA, (16, 24))
    show("A no-jump(M=%d)" % MA[1], E2, [64, 64], [MA[1]]*2, [MA[0]+1, MA[1]], tA)
    # A': big jump (80 §2.3 style), 100 -> 300 on [12,20,28], p=64, tau = 6.03 (so radial side is fine)
    show("A' jump 100/300 tau6", [12, 20, 28], [64, 64], [100, 300], [101, 200, 300], [6.03, 6.03])
    # C: the real 71 ring layout, restricted to its inner 4 elements [1,1.5,2.5,4,12] (full 15-element runs take
    #    ~250 s per m on the sandbox; m=0 and 91 full-layout values are in the header of m603_orth.log)
    Mr = ring_M(EDGES, TARGET); Ec, Pc, Mc, tc = EDGES[:5], P_71[:4], Mr[:4], TARGET[:4]
    print("# C: 71 ring layout inner [1,12], M_e =", Mc, "p =", Pc)
    show("C 71 ring inner", Ec, Pc, Mc, [91, 92, 145, 146, 212, 263], tc, (16,))
    show("C 71 ring inner", Ec, Pc, Mc, [92], tc, (24,))
    # D: same 4 elements with global M = 603 (80 §2.4 binder [1.5,2.5], sin2_B = 1.5e-3 at m = 603)
    show("D 71 globalM inner", Ec, Pc, [603]*4, [302, 603], tc, (16, 24))
    print("# total %.0f s" % (time.time()-T0))
