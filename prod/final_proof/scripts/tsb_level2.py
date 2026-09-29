#!/usr/bin/env python3
"""118 (tsb): the Level-2 / Poincare inputs of g_T evaluated on T* (adjoint-Stokes-orthogonal tail) in 97's exact 1-D
per-psi-mode model (tailsplit_core.Mode, a-orthonormal coordinates).  T*_k = {t' in V : <(ikOm+nuA)y, A t'> = 0, y in J_B}
= null(QJ^H G^H), G = nu I + ik Om G1.  Reports zone-weighted level-2 S2 (needs <= 1; 109 sec 1.2 convention), global
Poincare Lam = 1/sqrt(sup b1/a), sin^2_a(J,T*), and the Stokes coercivity identity check
   Re <Sigma^S u, A u> = nu ||A u||^2 on T*   (Sigma^S = G_tt - G_tc G_cc^-1 G_ct;  G_tc = 0 on T* by construction).
Run: OMP_NUM_THREADS=1 python3 scripts/tsb_level2.py > scripts/tsb_level2.log   (<2 min). Float, IND."""
import sys, os, numpy as np
from scipy.linalg import null_space, eigh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tailsplit_core import Mode, weights, orth
from tailsplit_layout_defs import lay
Om, nu = 0.438, 2/65
def run(tag, E, P, M, m, Lt, ks=(200, 290)):
    md = Mode(E, P, M, m, Lt); w2, _ = weights(E); G1 = md.G1y(); G1 = (G1+G1.T)/2
    QJ = orth(md.YJ); TB = md.tail_basis("B"); TP = md.tail_basis("perp")
    lam = lambda T: 1/np.sqrt(np.linalg.eigvalsh(T.conj().T @ G1 @ T).max())
    print(f"[{tag}] m={m} nJ={QJ.shape[1]} nV={md.nc} | T_B: S2={md.sup(TB, w2):.3f} Lam={lam(TB):.2f} sin2={md.sin2(TB):.3f}"
          f" | T_perp: S2={md.sup(TP, w2):.3f} Lam={lam(TP):.2f}")
    for k in ks:
        G = nu*np.eye(md.nc) + 1j*k*Om*G1
        Ts = orth(null_space(QJ.conj().T @ G.conj().T))
        adj = np.abs(Ts.conj().T @ G @ QJ).max()
        # Stokes Schur on T*: rows T*, cols T*; cross rows T* x cols J vanishes
        Gtt = Ts.conj().T @ G @ Ts
        Sig = Gtt - (Ts.conj().T @ G @ QJ) @ np.linalg.solve(QJ.conj().T @ G @ QJ, QJ.conj().T @ G @ Ts)
        coer = np.linalg.eigvalsh((Sig + Sig.conj().T)/2).min()
        gS = np.linalg.svd(np.linalg.inv(Sig), compute_uv=False)[0]
        # T_B Stokes Schur for comparison
        GttB = TB.T @ G @ TB
        SigB = GttB - (TB.T @ G @ QJ) @ np.linalg.solve(QJ.conj().T @ G @ QJ, QJ.conj().T @ G @ TB)
        gSB = np.linalg.svd(np.linalg.inv(SigB), compute_uv=False)[0]
        print(f"   k={k}: T*: S2={md.sup(Ts, w2):.3f} Lam={lam(Ts):.2f} sin2={md.sin2(Ts):.3f} adjcross={adj:.1e}"
              f" | Stokes Schur: coer/nu T*={coer/nu:.4f}  nu*||Sig^-1|| T*={nu*gS:.4f}  T_B={nu*gSB:.4f}", flush=True)
E = [12, 20, 28]; P = [32, 32]
run("small", E, P, [300, 300], 101, 24)
run("small", E, P, [300, 300], 50, 24)
E, P, M = lay("L80f")
for m in (0, 219, 400): run("L80f", E, P, M, m, 12)
