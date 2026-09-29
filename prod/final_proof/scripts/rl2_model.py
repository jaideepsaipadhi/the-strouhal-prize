#!/usr/bin/env python3
"""159 (rl2): two-level test of the T*_L tail bound on the REAL mean flow (pol_k16 time mean), 139's model.

Rich space = layout polys of degree p_e + Lt_tot.  Split the tail (bubbles above the core) into
   V-tail = bubbles p_e-5 .. p_e+Lt_V-6   (the (C1)-(C2) certified block, T*_L = E T_B)
   W      = bubbles p_e+Lt_V-5 .. p_e+Lt_tot-6  (the 'outer tail', the (C3) block).
With E = [-C; I], C = L_cc^{-H} L_tail,c^H over the FULL tail (Lemma 139-L), Sig = E^H L E is the exact Schur complement
(143-I) and its (v,v) block equals the V-only T*_L Schur complement (same C columns).  Reports, per k:
  nu*g_V            = nu ||Sig_vv^{-1}||   (Gt_vv norm; = 139's lever number when Lt_V = 139's Lt)
  nu*g_full         = nu ||Sig^{-1}||      (Gt norm; the truth for this truncation)
  gW0/nu            = lambda_min herm(L_WW) / nu in the a-norm of the PURE W bubbles (Level-2 coercivity, no J loss)
  nu*g_W            = nu ||Sig_ww^{-1}||   (Gt_ww norm)
  eps_vw, eps_wv    = ||D^-1/2 Sig_vw D^-1/2||, ||.._wv..||  (D = blkdiag Gt), their Stokes-only / transport-only parts
  c_vw              = Gt cross-angle  ||Gt_vv^-1/2 Gt_vw Gt_ww^-1/2||
  bound             = nu*g_V / (1 - g_V g_W eps_vw eps_wv)  (two-level Schur, D-norm, v-block)
  sin2              = sin^2_a(J, T*_L full)  (the ||C|| penalty factor, 109 section 2)
Usage: OMP_NUM_THREADS=2 python3 scripts/rl2_model.py LAYOUT Lt_V Lt_tot Mq k1,k2,..   Float, IND."""
import sys, os, time
import numpy as np, scipy.linalg as sl
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from qsr_core import Model, MeanFlow, nu, layout

lay, LtV, Lt, Mq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
ks = [int(s) for s in sys.argv[5].split(',')]
t0 = time.time(); mf = MeanFlow(); md = Model(lay, Lt, Mq, mf)
_, p = layout(lay)
deg = {}
for (e, kk), j in md.B.bubble_idx.items(): deg[j] = (e, kk)
isW = np.array([deg[j][1] > p[deg[j][0]] - 6 + LtV for j in md.tidx])
nm, nl, nc, nt = md.nm, md.nl, md.nc, md.nt
ic = np.concatenate([m*nl + np.arange(nc) for m in range(nm)])
iv = np.concatenate([m*nl + nc + np.flatnonzero(~isW) for m in range(nm)])
iw = np.concatenate([m*nl + nc + np.flatnonzero(isW) for m in range(nm)])
print(f"# rl2 two-level, layout {lay} Lt_V={LtV} Lt_tot={Lt} Mq={Mq}: nc/m={nc} nv/m={int((~isW).sum())} nw/m={int(isW.sum())} "
      f"| build {time.time()-t0:.0f}s", flush=True)
print("#   k | nu*g_V  nu*g_full  ratio | gW0/nu  nu*g_W | eps_vw/nu^-1 eps_wv/nu^-1 (Stokes|transp) | c_vw | bound  | sin2 full / V")
h = lambda A: (A + A.conj().T)/2
N = nm*nl
Tr = md.dense_T()
for k in ks:
    L = Tr.copy(); Ls = np.zeros((N, N), complex); Ga = np.zeros((N, N), complex)
    for m in range(nm):
        s_ = slice(m*nl, (m+1)*nl)
        Ls[s_, s_] = 1j*k*mf.Om*md.Mk[m] + nu*md.Vis[m]; Ga[s_, s_] = md.Ga[m]
    L += Ls
    it = np.concatenate([iv, iw]); nv, nw = len(iv), len(iw)
    lu = sl.lu_factor(L[np.ix_(ic, ic)].conj().T)
    C = sl.lu_solve(lu, L[np.ix_(it, ic)].conj().T)
    E = np.zeros((N, len(it)), complex); E[ic] = -C; E[it, np.arange(len(it))] = 1.0
    Sig = E.conj().T @ L @ E; SigS = E.conj().T @ Ls @ E; SigT = Sig - SigS
    Gt = h(E.conj().T @ Ga @ E)
    def gnorm(S, G):
        Lg = sl.cholesky(G, lower=True)
        Sn = sl.solve_triangular(Lg, sl.solve_triangular(Lg, S, lower=True).conj().T, lower=True).conj().T
        return Sn
    v, w = slice(0, nv), slice(nv, nv+nw)
    gfull = 1/np.linalg.svd(gnorm(Sig, Gt), compute_uv=False)[-1]
    Svv = gnorm(Sig[v, v], Gt[v, v]); gV = 1/np.linalg.svd(Svv, compute_uv=False)[-1]
    Sww = gnorm(Sig[w, w], Gt[w, w]); gW = 1/np.linalg.svd(Sww, compute_uv=False)[-1]
    # pure-bubble W block, a-norm of the bubbles themselves (no J correction): Level-2 coercivity
    Lw = gnorm(L[np.ix_(iw, iw)], h(Ga[np.ix_(iw, iw)])); gW0 = np.linalg.eigvalsh(h(Lw))[0]
    Dv = sl.cholesky(Gt[v, v], lower=True); Dw = sl.cholesky(Gt[w, w], lower=True)
    off = lambda S, A, B: sl.solve_triangular(A, sl.solve_triangular(B, S.conj().T, lower=True).conj().T, lower=True)
    nrm2 = lambda X: np.linalg.norm(X, 2)
    evw, ewv = nrm2(off(Sig[v, w], Dv, Dw)), nrm2(off(Sig[w, v], Dw, Dv))
    evwS, ewvS = nrm2(off(SigS[v, w], Dv, Dw)), nrm2(off(SigS[w, v], Dw, Dv))
    evwT, ewvT = nrm2(off(SigT[v, w], Dv, Dw)), nrm2(off(SigT[w, v], Dw, Dv))
    cvw = nrm2(off(Gt[v, w], Dv, Dw))
    den = 1 - gV*gW*evw*ewv
    bound = nu*gV/den if den > 0 else float('inf')
    # sin^2_a(J, T*_L) on full tail and on V-tail
    def sin2(ix, EE):
        G = h(EE.conj().T @ Ga @ EE)
        Gp = Ga[np.ix_(ix, ix)] - Ga[np.ix_(ix, ic)] @ sl.solve(Ga[np.ix_(ic, ic)], Ga[np.ix_(ic, ix)])
        return sl.eigh(h(Gp), G, eigvals_only=True)[0]
    s2f = sin2(it, E); s2v = sin2(iv, E[:, v])
    print(f" {k:4d} | {nu*gV:.4f} {nu*gfull:.4f} {gfull/gV:.4f} | {gW0/nu:7.4f} {nu*gW:.4f} | "
          f"{evw/nu:.3e} {ewv/nu:.3e} ({evwS/nu:.2e},{ewvS/nu:.2e}|{evwT/nu:.2e},{ewvT/nu:.2e}) | {cvw:.3f} | {bound:.4f} | "
          f"{s2f:.4f} / {s2v:.4f}", flush=True)
print(f"# total {time.time()-t0:.0f}s")
