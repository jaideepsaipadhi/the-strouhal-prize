#!/usr/bin/env python3
"""109 (px13): spectral J_spec of FIXED dim N (= dim J_B on the original L80f) computed inside a V_s with far-element
radial p raised (r >= 28) by factor f; tail = a-complement in V (V_s + Lt bubbles). Reports the Stokes cross at k=290
(which is 91's lam^S/sigma_ct driver) and the zone-weighted S2, vs T_perp on the same V.
Run: OMP_NUM_THREADS=1 python3 scripts/px13_specP.py > scripts/px13_specP.log. Float, IND."""
import sys, numpy as np
from scipy.linalg import eigh
from tailsplit_core import Mode, weights, orth
from tailsplit_layout_defs import lay
Om, nu, k = 0.438, 2/65, 290
def comp(J):
    Qf, _ = np.linalg.qr(J, mode="complete"); return Qf[:, J.shape[1]:]
E, P0, M = lay("L80f")
for m in (0, 219, 400):
    NB0 = int(Mode(E, P0, M, m, 0).inJ.sum())
    for f in (1.0, 1.5, 2.0):
        P = [int(round(p*f)) if a >= 28 else p for p, a in zip(P0, E[:-1])]
        md = Mode(E, P, M, m, 8); w2, _ = weights(E); G1 = md.G1y(); G1 = (G1+G1.T)/2
        G = nu*np.eye(md.nc) + 1j*k*Om*G1
        cr = lambda J, T: np.linalg.svd(J.conj().T @ G @ T, compute_uv=False)[0]
        NB = int(md.inJ.sum()); TP = md.tail_basis("perp")
        cols = list(np.where(md.inJ)[0]); Qs = orth(md.R[:, cols])
        w, V = eigh(Qs.T @ G1 @ Qs); V = V[:, ::-1]
        out = []
        for N in (NB0, int(0.75*NB0)):
            J = Qs @ V[:, :N]; T = comp(J)
            out.append(f"N={N}: cross={cr(J, T):.3e} S2={md.sup(T, w2):.3f}")
        print(f"m={m} far p x{f}: dim J_B={NB} dimV={md.nc} | perp(J_B): cross={cr(orth(md.YJ), TP):.3e} S2={md.sup(TP, w2):.3f} | spec in J_B-space: " + " | ".join(out), flush=True)
