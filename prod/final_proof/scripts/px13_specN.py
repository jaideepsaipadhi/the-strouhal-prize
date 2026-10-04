#!/usr/bin/env python3
"""109 (px13): spectral split -- how large must N = dim J_spec be for (i) zone-weighted level-2 S2 <= 1 on the tail,
(ii) small truncation residual of the Stokes cross (J_spec computed in V_s, tail = a-complement in the richer V)?
Run: OMP_NUM_THREADS=1 python3 scripts/px13_specN.py > scripts/px13_specN.log  (~2 min). Float, IND.
Cost ratio reported as N/dim J_B (per mode; the per-harmonic core dof scale like this ratio)."""
import sys, numpy as np
from scipy.linalg import eigh
from tailsplit_core import Mode, weights, orth
from tailsplit_layout_defs import lay
Om, nu, k = 0.438, 2/65, 290
def run(tag, E, P, M, m, Lt, Lts_list, fracs):
    md = Mode(E, P, M, m, Lt); w2, _ = weights(E); G1 = md.G1y(); G1 = (G1+G1.T)/2
    NB = int(md.inJ.sum()); G = nu*np.eye(md.nc) + 1j*k*Om*G1
    print(f"[{tag}] m={m} dim J_B={NB} dim V(Lt={Lt})={md.nc}  (T_B: S2={md.sup(md.tail_basis('B'), w2):.3f})")
    for Lts in Lts_list:
        cols = []; j = 0
        for e in range(md.ne):
            for n in range(0, max(P[e]-5, 0)+Lt):
                if n < max(P[e]-5, 0)+Lts: cols.append(j)
                j += 1
        cols += list(range(j, md.nc))
        Qs = orth(md.R[:, cols]); w, V = eigh(Qs.T @ G1 @ Qs); V = V[:, ::-1]; w = w[::-1]
        for f in fracs:
            N = int(round(f*NB))
            if N >= len(cols): continue
            J = Qs @ V[:, :N]; Qf, _ = np.linalg.qr(J, mode="complete"); T = Qf[:, N:]
            cr = np.linalg.svd(J.conj().T @ G @ T, compute_uv=False)[0]
            print(f"   Lt_s={Lts:2d} dimV_s={len(cols)}  N/NB={f:.2f} N={N}: S2={md.sup(T, w2):.3f} Lam_T(V_s)={1/np.sqrt(w[N]):.2f} "
                  f"cross_k290={cr:.2e}")
    sys.stdout.flush()
E = [12, 20, 28]; P = [32, 32]
run("small", E, P, [300, 300], 101, 24, [16], [1.0, 1.1, 1.2, 1.3, 1.5])
run("small", E, P, [300, 300], 50, 24, [16], [1.0, 1.2, 1.4, 1.6])
E, P, M = lay("L80f")
for m in (0, 219, 400):
    run("L80f", E, P, M, m, 12, [4, 8], [1.0, 1.1, 1.2, 1.3])
