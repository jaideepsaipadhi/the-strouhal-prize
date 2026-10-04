#!/usr/bin/env python3
"""109 (px13): (a) residual of the Stokes cross vs N/dim V_s (convergence of the top of J_spec);
(b) WEIGHTED spectral split: J_w = {b_w/a > 1}, b_w = sum_e t_e^2 b2_e (so S2 <= 1 by construction, minimal dim by
Courant); its Stokes cross at k = 290.  Run: OMP_NUM_THREADS=1 python3 scripts/px13_specW.py > scripts/px13_specW.log. Float, IND."""
import sys, numpy as np
from scipy.linalg import eigh
from tailsplit_core import Mode, weights, orth
from tailsplit_layout_defs import lay
Om, nu, k = 0.438, 2/65, 290
def comp(J):
    Qf, _ = np.linalg.qr(J, mode="complete"); return Qf[:, J.shape[1]:]
def run(tag, E, P, M, m, Lt):
    md = Mode(E, P, M, m, Lt); w2, _ = weights(E); G1 = md.G1y(); G1 = (G1+G1.T)/2
    NB = int(md.inJ.sum()); G = nu*np.eye(md.nc) + 1j*k*Om*G1
    cr = lambda J, T: np.linalg.svd(J.conj().T @ G @ T, compute_uv=False)[0]
    TP = md.tail_basis("perp")
    print(f"[{tag}] m={m} NB={NB} dimV={md.nc}: perp cross={cr(orth(md.YJ), TP):.3e}")
    # (a) V_s = lowest-degree nested subspace of dim ~ 2N etc: use J = N lowest of V_s = V with Lt_s
    for Lts in (0, 4):
        cols = []; j = 0
        for e in range(md.ne):
            for n in range(0, max(P[e]-5, 0)+Lt):
                if n < max(P[e]-5, 0)+Lts: cols.append(j)
                j += 1
        cols += list(range(j, md.nc)); Qs = orth(md.R[:, cols])
        w, V = eigh(Qs.T @ G1 @ Qs); V = V[:, ::-1]
        for f in (0.25, 0.5, 0.75):
            N = int(f*len(cols)); J = Qs @ V[:, :N]
            print(f"   (a) Lt_s={Lts} dimV_s={len(cols)} N={N} ({N/NB:.2f} NB): cross={cr(J, comp(J)):.2e}")
    # (b) weighted pencil in full V
    Bw = np.zeros((md.nc, md.nc))
    Bl = md._elem(np.eye(md.nc), "b2")
    for e in range(md.ne): Bw += w2[e]*(Bl[e].T @ Bl[e])
    Bw = (Bw+Bw.T)/2; w, V = eigh(Bw); V = V[:, ::-1]; w = w[::-1]
    Nw = int((w > 1.0).sum()); J = V[:, :Nw]; T = comp(J)
    print(f"   (b) weighted split: N_w={Nw} ({Nw/NB:.2f} NB)  S2={md.sup(T, w2):.3f}  cross={cr(J, T):.3e}")
    sys.stdout.flush()
E = [12, 20, 28]; P = [32, 32]
run("small", E, P, [300, 300], 101, 24)
E, P, M = lay("L80f")
for m in (0, 219, 400):
    run("L80f", E, P, M, m, 12)
