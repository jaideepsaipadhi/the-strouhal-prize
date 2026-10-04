"""141: same embeddings as res_embed.py, residual rows Jacobi-scaled by the test function's H2 size
s_{m,j} = ||Delta_m phi_j||_{L2(r dr)} (a proxy for the dual norm the proof uses; raw pairings grow ~p^4/h^4).
Also a synthetic check of what 'outside' means for the p-embedding. usage: res_scaled.py [case...]"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from res_embed import *

def scale(size):
    C = gc._core_for(size); b = C.basis
    rq, wq = b.quad(C.npts)
    E0, E1, E2 = b.eval(rq, 0), b.eval(rq, 1), b.eval(rq, 2)
    L = E2 + E1 / rq[:, None]
    A = np.einsum("q,qj->j", wq * rq, L**2); B = -2*np.einsum("q,qj->j", wq * rq, L * E0 / rq[:, None]**2)
    Cc = np.einsum("q,qj->j", wq * rq, E0**2 / rq[:, None]**4)
    m = np.abs(C.mv)[:, None]
    return np.sqrt(A[None] + m**2 * B[None] + m**4 * Cc[None])      # (2M+1, n)

def case(nm, ch):
    size, c, Om = load(nm); E, p, M, K = map(int, size.split(","))
    Kf, Mf, pf = ch.get("K", K), ch.get("M", M), ch.get("p", p)
    sf = "%d,%d,%d,%d" % (E, pf, Mf, Kf)
    T = radial_map(size, sf)[0] if pf != p else None
    R = res_c(embed(c, K, M, Kf, Mf, T), Om, sf)
    S = scale(sf); Rs = R / S[None]
    if T is not None:
        # coarse test span in scaled coordinates: rows R_c = R_f @ T; project R_f onto range(T) in unscaled space,
        # then scale the remainder (conservative: the remainder is what no coarse test function sees)
        Q, _ = np.linalg.qr(T); Rout = (R - R @ (Q @ Q.T)) / S[None]; Rin = (R @ (Q @ Q.T)) / S[None]
    else:
        mask = split(R, K, M); Rin = np.where(mask, Rs, 0); Rout = np.where(mask, 0, Rs)
    b = gc._core_for(sf).basis; owner = np.array([b.elem_of(j) for j in range(b.n)])
    rec = dict(size=sf, inside=float(np.linalg.norm(Rin)), outside=float(np.linalg.norm(Rout)),
               out_k=per_k(Rout), out_m=per_m(Rout), out_el=[float(np.linalg.norm(Rout[:, :, owner == e])) for e in range(owner.max()+1)])
    print("%s->%s scaled: inside %.3e OUTSIDE %.3e" % (nm, sf, rec["inside"], rec["outside"]))
    print("   out_k", " ".join("%.1e" % v for v in rec["out_k"]))
    print("   out_m(every 4)", " ".join("%.1e" % v for v in rec["out_m"][::4]))
    print("   out_el", " ".join("%.1e" % v for v in rec["out_el"]), flush=True)
    return "%s->%s" % (nm, sf), rec

if __name__ == "__main__":
    cases = [("pol_k16", dict(K=24)), ("pol_k8", dict(K=16)), ("pol_k16", dict(p=14)), ("pol_k16", dict(M=72))]
    out = dict(case(*c) for c in cases)
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "res_scaled.json"), "w"), indent=1)
