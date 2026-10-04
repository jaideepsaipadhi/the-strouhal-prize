#!/usr/bin/env python3
"""109 (px13): Stokes-INVARIANT (spectral) core/tail split, per psi-mode, on 97's 1-D machinery.
J_spec := span of the N lowest eigenvectors of the pencil (a, b1) in a sub-space V_s of the rich space V
(a = ||Delta u||^2 ~ A-Gram, b1 = <grad u, grad v>); T := a-orthogonal complement of J_spec in V.
If V_s = V, J_spec is exactly invariant: both Stokes crosses  nu a(t,y) + i k Om b1(t,y)  vanish (sigma_ct = lam^S = 0),
sin2 = 1, and sup_T b1/a = 1/Lam_T^2 is the (N+1)-st pencil eigenvalue (Poincare BY CONSTRUCTION).
If V_s < V (certified truncation), the cross is the eigen-residual (reported).
Compared against T_B (80) and T_perp (97) with the same N = dim J_B.
Run: OMP_NUM_THREADS=1 python3 scripts/px13_spec.py > scripts/px13_spec.log   (~1-3 min). Float, IND."""
import sys, time, numpy as np
from scipy.linalg import eigh
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from tailsplit_core import Mode, weights, orth
from tailsplit_layout_defs import lay
Om, nu = 0.438, 2/65

def spec_split(md, cols_s=None):
    """J_spec from V_s (column subset, y-coords restricted), returned as a-orthonormal basis in V (y coords)."""
    nc = md.nc; G1 = md.G1y(); G1 = (G1 + G1.T)/2
    N = int(md.inJ.sum())
    if cols_s is None:
        w, V = eigh(G1)                      # a = I in y coords; b1 eigen mu = 1/lambda
        J = V[:, ::-1][:, :N]; mu = w[::-1]
        return J, N, mu
    # V_s = span of R[:, cols_s] (a-orthonormalise, then pencil inside)
    Qs = orth(md.R[:, cols_s])
    w, V = eigh(Qs.T @ G1 @ Qs)
    J = Qs @ V[:, ::-1][:, :N]
    return J, N, w[::-1]

def cross(md, J, T, k):
    G = nu*np.eye(md.nc) + 1j*k*Om*md.G1y()
    return np.linalg.svd(J.conj().T @ G @ T, compute_uv=False)[0]

def comp(J, nc):
    Qf, _ = np.linalg.qr(J, mode="complete"); return Qf[:, J.shape[1]:]

def report(tag, E, P, M, m, Lt, ks=(25, 130, 290), extra_Lts=(4,)):
    t0 = time.time()
    md = Mode(E, P, M, m, Lt); w2, w0 = weights(E); G1 = md.G1y()
    out = []
    for kind in ["B", "perp"]:
        NT = md.tail_basis(kind)
        pc = np.linalg.svd(NT.conj().T @ G1 @ NT, compute_uv=False)[0]
        out.append((kind, md.sin2(NT), md.sup(NT, w2), 1/np.sqrt(pc), [md.sigma_ct(NT, k, Om, nu) for k in ks]))
    J, N, mu = spec_split(md); T = comp(J, md.nc)
    pc = mu[N] if N < len(mu) else 0.0
    out.append(("spec", 1.0, md.sup(T, w2), 1/np.sqrt(pc), [cross(md, J, T, k) for k in ks]))
    print(f"[{tag}] m={m} N=dim J={N} dim V={md.nc} ({time.time()-t0:.1f}s)")
    for kind, s2, S2, LT, sc in out:
        print(f"   {kind:5s}: sin2={s2:.3f}  S2(zone-weighted level-2)={S2:.3f}  Lam_T(=1/sqrt sup b1/a)={LT:.3f}  "
              f"cross(k={ks})=" + " ".join(f"{x:.2e}" for x in sc))
    # certified truncation: J_spec from V_s = J_B cols + bubbles up to (p_e-5)+Lt_s, tail = complement in V (Lt)
    for Lts in extra_Lts:
        cols = []
        j = 0
        for e in range(md.ne):
            p = P[e]
            for n in range(0, max(p-5, 0)+Lt):
                if n < max(p-5, 0)+Lts: cols.append(j)
                j += 1
        cols += list(range(j, md.nc))       # all nodal + wall fns
        Js, _, _ = spec_split(md, cols); Ts = comp(Js, md.nc)
        print(f"   spec from V_s (Lt_s={Lts}, dim {len(cols)}) vs tail in V (Lt={Lt}): cross(k)=" +
              " ".join(f"{cross(md, Js, Ts, k):.2e}" for k in ks) + f"   S2={md.sup(Ts, w2):.3f}")
    sys.stdout.flush()

if __name__ == "__main__":
    E = [12, 20, 28]; P = [32, 32]
    for m in (50, 101, 200):
        report("small [12,20,28] p32 M=(300,300)", E, P, [300, 300], m, 16)
    E, P, M = lay("L80f")
    for m in (0, 219, 400):
        report("L80f", E, P, M, m, 8, extra_Lts=(2,))
