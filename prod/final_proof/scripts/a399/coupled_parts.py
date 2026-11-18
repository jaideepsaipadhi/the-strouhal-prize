"""coupled_parts.py -- build the COUPLED (all harmonics) partition for certinv2 from per-harmonic partitions (399).
The k-coupling is pointwise in space, so element e of the coupled system = union over k of element e of each harmonic;
interface block i = union over k of interface i.  certinv2's structural hypotheses (interiors don't couple; chain interfaces)
then hold unchanged.  Ordering: global index = offset[k] + local index."""
import numpy as np, scipy.sparse as sp, sys
sys.path.insert(0, '/root/cyl/prod/final_proof/scripts')
import certinv2 as C

def merge_parts(parts_k, sizes):
    off = np.concatenate([[0], np.cumsum(sizes)])
    E = len(parts_k[0]['elems']); G = len(parts_k[0]['iface'])
    elems = [np.concatenate([off[k] + p['elems'][e] for k, p in enumerate(parts_k)]) for e in range(E)]
    iface = [np.concatenate([off[k] + p['iface'][g] for k, p in enumerate(parts_k)]) for g in range(G)]
    return dict(elems=elems, iface=iface), off

def coupled_synth(K=4, E=4, q=3, ma=6, mb=1, eps=0.3, seed=0):
    """K synthetic harmonic chains + node-diagonal (in r) dense-in-angle coupling between k and k+j, |j|<=mb."""
    rng = np.random.default_rng(seed)
    Ls, Ps, Ws = [], [], []
    for k in range(K):
        L, P, w = C.synth_chain(E, q, ma, seed=seed + k, diag=4.0 + 0.5*k)
        Ls.append(L); Ps.append(P); Ws.append(w)
    n = Ls[0].shape[0]; R = n//ma
    blocks = [[None]*K for _ in range(K)]
    for k in range(K): blocks[k][k] = Ls[k]
    for k in range(K):
        for j in range(1, mb + 1):
            if k + j < K:
                for a, b in ((k, k + j), (k + j, k)):
                    Cb = sp.block_diag([eps/np.sqrt(ma)*rng.standard_normal((ma, ma)) for _ in range(R)])
                    blocks[a][b] = Cb
    L = sp.bmat(blocks, format='csr')
    parts, off = merge_parts(Ps, [n]*K)
    return L, parts, np.concatenate(Ws)

if __name__ == '__main__':
    import time
    for K in (2, 4, 8):
        L, P, w = coupled_synth(K=K)
        t = time.time(); r = C.certify2(L, P, w=w); dt = time.time() - t
        tru = C._true(L, w)
        print(f"K={K} n={L.shape[0]} cert={r['bound'] if isinstance(r, dict) else r:.6g} true={tru:.6g} t={dt:.2f}s")
