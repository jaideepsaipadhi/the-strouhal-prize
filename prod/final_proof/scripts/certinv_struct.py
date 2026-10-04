"""certinv_struct.py -- STRUCTURED certified inverse bound for radial-element blocks (55_COST_71GB.md §2).

Problem: L is block-structured as radial elements e = 0..E-1 (interiors I_e, dense n_e x n_e) separated by interfaces
G_j (j = 0..E-2, dense s x s) between element j and j+1.  I_e couples only to G_{e-1}, G_e; interfaces couple only to
their two neighbour elements (no G-G coupling across elements, no I_e-I_f coupling).  This is the energy-route
per-harmonic block after static condensation (H^3 radial elements x angular Fourier, 47 §4).

Rigorous bound on ||L*^{-1}||_w (weighted row-sum norm, as certinv.py) WITHOUT ever forming an n x n object:
  1. a_e >= ||A_ee^{-1}||_w          (certinv dense on the element block, weights w|I_e)  => |A_ee^{-1}| w_e <= a_e w_e
  2. W_e ~ A_ee^{-1} A_eG (float) with entrywise radius  radW = a_e * ||r_col||_w * w_e ,
     r = A_eG - A_ee W_e bounded as in certinv:  |r| <= |fl r|(1+u) + 2 gamma_p |A_ee||W_e|
  3. S = A_GG - sum_e A_Ge W_e  (block tridiagonal in the interfaces), entrywise radius radS from radW + rounding
  4. g = w_G + sum_e |A_Ge| (a_e w_e)   (>= |V| w_I + w_G, V = A_GI A_II^{-1})
  5. sigma >= ||S*^{-1}||_g           (certinv with Lrad = radS, weights g)  => |S*^{-1}| g <= sigma g
  6. block inverse formula, entrywise majorant:
        rows in I_e :  a_e + sigma * ((|W_e| + radW) g)_i / w_i
        rows in G   :  sigma * g_i / w_i
     ||L*^{-1}||_w <= max of these (inflated for rounding of the nonnegative sums).
Memory: one element (3 n_e^2) at a time + the block-tridiagonal S (3 (E-1) s^2 and its factor).  Never n^2.

CLI:
  python3 certinv_struct.py test             tightness vs monolithic certinv (dense) at small E        (~1 min)
  python3 certinv_struct.py mem  E ne s      one structured run, prints peak RSS (use in a fresh process)
  python3 certinv_struct.py memscan          subprocess scan E = 4..64 at fixed ne, s: RSS vs n            (~5 min)
The sandbox operator is synthetic (radial chain x dense angular coupling); the RIGOR does not depend on it.
"""
import sys, os, json, time, resource, subprocess
import numpy as np, scipy.sparse as sp, scipy.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certinv as C

U = C.U


STRUCT_CRUDE = bool(int(os.environ.get('STRUCT_CRUDE', '0')))


def rss_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6


# ------------------------------------------------------------ synthetic radial-element operator (generated per block)
class Synth:
    """radial nodes r = 0..R-1, each an m-vector (angular).  Node blocks: D_r (dense) on the diagonal, -c_r^{+-} I + small
    dense off-diagonal.  Elements = runs of q interior nodes, interfaces = single nodes between them.  s = m."""
    def __init__(self, E, q, m, seed=0):
        self.E, self.q, self.m = E, q, m; self.R = E*q + (E - 1); self.seed = seed
        self.ne, self.s = q*m, m
        # global index: element e interior nodes, then interfaces;  node r -> (kind, idx)
        self.node_of_elem = [list(range(e*(q + 1), e*(q + 1) + q)) for e in range(E)]
        self.node_of_if = [e*(q + 1) + q for e in range(E - 1)]

    def _rng(self, *k): return np.random.default_rng(abs(hash((self.seed,) + k)) % 2**32)

    def blk(self, r, t):  # coupling node r -> node t (|r-t| <= 1)
        m = self.m; g = self._rng(r, t)
        if r == t:
            x = r/self.R
            return (4 + 2*x)*np.eye(m) + (0.8/np.sqrt(m))*g.standard_normal((m, m)) + np.diag(np.linspace(0, 1, m))
        pe = 0.4*(1 if t > r else -1)
        return -(1 + pe)*np.eye(m) + (0.1/np.sqrt(m))*g.standard_normal((m, m))

    def gather(self, rows, cols):  # dense block of L for node lists
        m = self.m; M = np.zeros((len(rows)*m, len(cols)*m))
        for a, r in enumerate(rows):
            for b, t in enumerate(cols):
                if abs(r - t) <= 1: M[a*m:(a + 1)*m, b*m:(b + 1)*m] = self.blk(r, t)
        return M

    def weights(self, nodes):
        m = self.m; th = np.linspace(0, 1, m)
        return np.concatenate([(1 + 3*r/self.R)*(1 + th) for r in nodes])

    def full(self):
        nodes = sum(self.node_of_elem, []) + self.node_of_if
        return self.gather(nodes, nodes), self.weights(nodes)


# ------------------------------------------------------------ rigorous helpers
def upmul(x, d): return x*float(np.nextafter((1 + U)**(d + 4), 2))


def structured_bound(S_, verbose=True):
    E, m, s = S_.E, S_.m, S_.s
    t0 = time.time(); nif = E - 1; nS = nif*s
    Sd = [S_.gather([r], [r]) for r in S_.node_of_if]          # interface diagonal blocks A_GG (local)
    Soff = {}                                                  # (j, j+1) couplings through element j+1 (Schur fill)
    radd = [np.zeros((s, s)) for _ in range(nif)]; radoff = {}
    wG = np.concatenate([S_.weights([r]) for r in S_.node_of_if]); g = wG.copy()
    elem_data = []                                             # (a_e, rowbound data) kept small: |W_e| g later
    for e in range(E):
        nodes = S_.node_of_elem[e]; adj = [j for j in (e - 1, e) if 0 <= j < nif]
        Aee = S_.gather(nodes, nodes); we = S_.weights(nodes)
        ce = C.certify(sp.csr_matrix(Aee), w=we, fac='dense', chunk=256)
        if ce['inv_bound'] is None: raise RuntimeError("element %d not certified" % e)
        a = ce['inv_bound']
        AeG = np.hstack([S_.gather(nodes, [S_.node_of_if[j]]) for j in adj])
        AGe = np.vstack([S_.gather([S_.node_of_if[j]], nodes) for j in adj])
        lu = sla.lu_factor(Aee, check_finite=False); W = sla.lu_solve(lu, AeG, check_finite=False)
        p = Aee.shape[0]
        r = np.abs(AeG - Aee @ W)*(1 + U) + 2*C.gam(p)*(np.abs(Aee) @ np.abs(W))
        rn = upmul((r/we[:, None]).max(0), p)                  # ||r_col||_w
        radW = upmul(a*np.outer(we, rn), 2)                    # |W* - W| <= radW
        # g contribution |V_e| w_e with V_e = A_Ge A_ee^{-1} computed explicitly (tighter than |A_Ge| a w_e):
        # rv = A_Ge - V A_ee,  |V* - V| w_e = |rv A_ee^{-1}| w_e <= |rv| (a w_e)
        V = sla.lu_solve(lu, AGe.T, trans=1, check_finite=False).T
        rv = np.abs(AGe - V @ Aee)*(1 + U) + 2*C.gam(p)*(np.abs(V) @ np.abs(Aee))
        gV = upmul(np.abs(V) @ we + rv @ (a*we), p + 2)
        if STRUCT_CRUDE: gV = upmul(np.abs(AGe) @ (a*we), p)
        # Schur contribution  -A_Ge W_e  and its radius |A_Ge| radW + 2 gamma |A_Ge||W|
        P = AGe @ W; Pr = upmul(np.abs(AGe) @ radW + 2*C.gam(p)*(np.abs(AGe) @ np.abs(W)), p)
        for bi, j in enumerate(adj):
            for bk, k in enumerate(adj):
                blk = P[bi*s:(bi + 1)*s, bk*s:(bk + 1)*s]; rb = Pr[bi*s:(bi + 1)*s, bk*s:(bk + 1)*s]
                if j == k: Sd[j] = Sd[j] - blk; radd[j] = radd[j] + rb
                else: Soff[(j, k)] = -blk; radoff[(j, k)] = rb
            g[j*s:(j + 1)*s] += gV[bi*s:(bi + 1)*s]
        elem_data.append((e, adj, a, np.abs(W) + radW, we))
        del Aee, lu, W, r, radW, P, Pr
    # the pod version keeps (|W_e|+radW) g only (n_e floats); here we keep |W| to evaluate after sigma: memory n_e*2s
    # assemble S sparse (block tridiagonal)
    rows, cols, vals, rv = [], [], [], []
    def put(j, k, B, R):
        I, J = np.meshgrid(np.arange(s) + j*s, np.arange(s) + k*s, indexing='ij')
        rows.append(I.ravel()); cols.append(J.ravel()); vals.append(B.ravel()); rv.append(R.ravel())
    for j in range(nif): put(j, j, Sd[j], radd[j])
    for (j, k), B in Soff.items(): put(j, k, B, radoff[(j, k)])
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    Ssp = sp.csr_matrix((np.concatenate(vals), (rows, cols)), shape=(nS, nS))
    Rsp = sp.csr_matrix((upmul(np.concatenate(rv), 3*s), (rows, cols)), shape=(nS, nS))
    cs = C.certify(Ssp, w=g, Lrad=Rsp, fac='splu', chunk=256)
    if cs['inv_bound'] is None: raise RuntimeError("S not certified")
    sig = cs['inv_bound']
    best = upmul(sig*(g/wG).max(), 4)
    for e, adj, a, Wa, we in elem_data:
        ga = np.concatenate([g[j*s:(j + 1)*s] for j in adj])
        best = max(best, upmul((a + sig*(Wa @ ga)/we).max(), Wa.shape[1] + 4))
    out = dict(E=E, n=E*S_.ne + nS, ne=S_.ne, s=s, nS=nS, sigma=sig, a_max=max(d[2] for d in elem_data),
               bound=best, t=time.time() - t0, peak_GB=rss_gb())
    if verbose: print(json.dumps(out))
    return out


def test():
    for E, q, m in [(3, 6, 24), (4, 8, 30), (6, 8, 30)]:
        S_ = Synth(E, q, m); L, w = S_.full()
        st = structured_bound(S_, verbose=False)
        mono = C.certify(sp.csr_matrix(L), w=w, fac='dense')
        tru = C._wnorm_np(np.linalg.inv(L), w)
        print("E=%d n=%d  structured %.6g  monolithic certinv %.6g  float-true %.6g  ratio struct/true %.3f"
              % (E, st['n'], st['bound'], mono['inv_bound'], tru, st['bound']/tru))


def memscan(ne_q=10, m=40):
    print("E  n  peak_GB(structured)  t_s   | monolithic dense would need ~6.5*8*n^2 B (measured) =")
    for E in (4, 8, 16, 32, 64):
        o = subprocess.run([sys.executable, __file__, 'mem', str(E), str(ne_q), str(m)], capture_output=True, text=True)
        d = json.loads(o.stdout.strip().splitlines()[-1]); n = d['n']
        print("%3d %6d  %.3f GB  %6.1f s  | dense %.2f GB   bound %.5g" % (E, n, d['peak_GB'], d['t'], 52*n*n/1e9, d['bound']))


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'test'
    if cmd == 'test': test()
    elif cmd == 'mem': structured_bound(Synth(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])))
    elif cmd == 'memscan': memscan()
    else: print(__doc__)
