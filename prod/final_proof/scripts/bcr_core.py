"""bcr_core.py -- doc 136: bordered coupled low-k core {0,+-1,+-2} of the REAL Re=65 orbit (pol_k8/pol_k16).
usage: python3 bcr_core.py K Mp [Kc=2] [Khi=0]
  K   : orbit file (8 or 16);  Mp: angular section |m| <= Mp (principal submatrix of the exact Jacobian:
        every entry = gal_jac.block with the FULL orbit c, bm = 2Mp covers every in-section coupling);
  Kc  : core harmonics |k| <= Kc;  Khi > Kc: also the coupling to Kc < |k| <= Khi (small-gain test).
Norm: coefficient l2 over all (k,m,j) (packed Fix(S) vectors reweighted by sqrt(multiplicity)); border weight 1.
Outputs (stdout, JSON line 'RESULT'):
  sigma_min list of M_b = [[A, u],[phi, 0]] (phase border + Omega column), cond, ||M_b^-1||;
  Floquet exponents mu nearest 0 of (A + mu G) v = 0 on the section (G = d/d(ik Omega) mass, trace rows 0);
  cosines of the bottom singular vector with t = d_tau xbar and with the Floquet (Landau) eigenvector;
  sigma_min after deflating the Landau direction (rank-1 border on it);
  with Khi: gamma = ||M_lo^-1 B_lh D_h^-1 B_hl|| (power it.), ||D_h^-1|| per k, ||B_lh||, ||B_hl||.
"""
import sys, os, json, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
from bcr_common import *
import gal_pc as P
from bcr_block import block_sec

K = int(sys.argv[1]); Mp = int(sys.argv[2]); Kc = int(sys.argv[3]) if len(sys.argv) > 3 else 2
Khi = int(sys.argv[4]) if len(sys.argv) > 4 else 0
T0 = time.time()
def log(*a): print(f"[{time.time()-T0:6.0f}s]", *a, flush=True)
size, x, C, c, Om = load(K)
M, n = C.M, C.n; nm = 2 * M + 1
U0, Pr0, Pi0 = P._pack_maps(K, M)
am, ak = P._slot_order(U0, K, M)

def slots(klo, khi):
    return np.nonzero((am <= Mp) & (ak >= klo) & (ak <= khi))[0]

def sec_idx(ks):
    """complex (k,m,j) flat indices (k in ks, |m|<=Mp) in the (2K+1, nm, n) layout, and block offsets."""
    return np.concatenate([((k + K) * nm + (np.arange(-Mp, Mp + 1) + M))[:, None] * n + np.arange(n)[None]
                           for k in ks]).ravel()

In = sp.identity(n, format="csr")
Ufull = sp.kron(U0, In, format="csr")            # complex full (2K+1)nm n  x  L0 n
Prf = sp.kron(Pr0, In, format="csr"); Pif = sp.kron(Pi0, In, format="csr")
mcol = np.asarray(abs(U0).power(2).sum(0)).ravel()     # multiplicity (coef-l2 norm^2 of a unit slot)

msec = (np.arange(-Mp, Mp + 1) + M)
def mslice(B):
    i = (msec[:, None] * n + np.arange(n)[None]).ravel()
    return B[i][:, i]

BLK = {}
def blk(k, kp, G=False):
    key = (k, kp)
    if key not in BLK:
        BLK[key] = block_sec(C, c, Om, k, kp, Mp)
    return BLK[key]

def packed(rows_sl, cols_sl, ks_out, ks_in, getblock):
    """real packed matrix rows_sl x cols_sl of the complex operator {getblock(k,kp)} (k in ks_out>=0, kp in ks_in)."""
    ri = sec_idx(ks_out); ci = sec_idx(ks_in)
    Jc = sp.bmat([[getblock(k, kp) for kp in ks_in] for k in ks_out], format="csr")
    rs = (rows_sl[:, None] * n + np.arange(n)[None]).ravel()
    cs = (cols_sl[:, None] * n + np.arange(n)[None]).ravel()
    Uc = Ufull[ci][:, cs]
    Y = Jc @ Uc
    A = Prf[rs][:, ri] @ sp.csr_matrix(Y.real) + Pif[rs][:, ri] @ sp.csr_matrix(Y.imag)
    wr = np.repeat(np.sqrt(mcol[rows_sl]), n); wc = np.repeat(np.sqrt(mcol[cols_sl]), n)
    return (sp.diags(wr) @ A @ sp.diags(1 / wc)).tocsc(), wr, wc

def vec_w(v, sl):  # packed full-length vector -> section, weighted
    return v.reshape(-1, n)[sl].ravel() * np.repeat(np.sqrt(mcol[sl]), n)

if os.environ.get("BCR_VERIFY"):
    for (k, kp) in ((1, 1), (2, 1)):
        B1 = block_sec(C, c, Om, k, kp, Mp); B2 = mslice(J.block(C, c, Om, k, kp, 2 * Mp).tocsr())
        log(f"verify block_sec vs gal_jac.block ({k},{kp}): rel {spla.norm(B1-B2)/spla.norm(B2):.2e}")
lo = slots(0, Kc)
klo = list(range(0, Kc + 1)); kin = list(range(-Kc, Kc + 1))
log(f"size {size} Om {Om:.8f} section Mp={Mp} Kc={Kc}: L={len(lo)*n}")
A, wr, wc = packed(lo, lo, klo, kin, blk)
log("A assembled nnz", A.nnz)
# mass G (block-diagonal in k, same for all k): (block(1,1)-block(0,0))/(i Om) on Galerkin rows, 0 on trace rows
Gm = (blk(1, 1) - blk(0, 0)) / (1j * Om)
ti = np.asarray(C.basis.trace_idx)
trrows = (np.arange(2 * Mp + 1)[:, None] * n + ti[None]).ravel()
Gm = Gm.tolil(); Gm[trrows, :] = 0; Gm = Gm.tocsr()
G, _, _ = packed(lo, lo, klo, kin, lambda k, kp: Gm if k == kp else sp.csr_matrix(Gm.shape))
u_full, phi_full = J.border(x, size)
u = vec_w(u_full, lo)
phi = phi_full.reshape(-1, n)[lo].ravel() / np.repeat(np.sqrt(mcol[lo]), n)   # row functional in weighted coords
t_full = gf.pack(1j * np.arange(-K, K + 1)[:, None, None] * c, -1).ravel().real   # d_tau xbar
t = vec_w(t_full, lo)
L = A.shape[0]
Mb = sp.bmat([[A, sp.csc_matrix(u[:, None])], [sp.csr_matrix(phi[None, :]), None]], format="csc")
An = spla.norm(A, 2) if False else spla.svds(A, k=1, return_singular_vectors=False)[0]
res = dict(K=K, Mp=Mp, Kc=Kc, L=L, Om=Om, normA=float(An),
           At_rel=float(np.linalg.norm(A @ t) / (An * np.linalg.norm(t))), phi_t=float(phi @ t))
log("||A||", An, "|At|/|A||t|", res["At_rel"], "phi.t", res["phi_t"])

def smallest_sv(Mx, k=6):
    lu = spla.splu(Mx.tocsc(), permc_spec="COLAMD")
    N = Mx.shape[0]
    op = spla.LinearOperator((N, N), matvec=lambda v: lu.solve(lu.solve(v, trans="T")), dtype=float)
    # (M^T M)^{-1} = M^{-1} M^{-T}
    ev, V = spla.eigsh(op, k=k, which="LM", tol=1e-10)
    o = np.argsort(-ev); ev, V = ev[o], V[:, o]
    s = 1 / np.sqrt(ev)
    # V are left sing vecs of M^{-T}... eigvecs of M^{-1}M^{-T} = left sing vecs of M^{-1} = right of M^T -> left of M
    Rv = np.column_stack([lu.solve(V[:, i], trans="T") for i in range(k)])   # M^{-T} y ~ right sing vec of M
    Rv /= np.linalg.norm(Rv, axis=0)
    return s, V, Rv, lu

s, Lv, Rv, lub = smallest_sv(Mb)
res["sig_bordered"] = s.tolist(); res["inv_bordered"] = float(1 / s[0]); res["cond_bordered"] = float(An / s[0])
log("bordered sigma_min", s)
sA, LvA, RvA, luA = smallest_sv(A)
res["sig_field"] = sA.tolist()
tn = t / np.linalg.norm(t)
res["cos_field_bottom_t"] = [float(abs(RvA[:, i] @ tn)) for i in range(3)]
log("field A sigma_min", sA, "cos(v_i, t)", res["cos_field_bottom_t"])
# Floquet: (A + mu G) v = 0  <=>  A^{-1} G v = -1/mu v
opF = spla.LinearOperator((L, L), matvec=lambda v: luA.solve(G @ v), dtype=float)
ev, EV = spla.eigs(opF, k=10, which="LM", tol=1e-10)
mu = -1 / ev
o = np.argsort(abs(mu)); mu, EV = mu[o], EV[:, o]
res["floquet_mu"] = [[float(z.real), float(z.imag)] for z in mu]
log("Floquet mu nearest 0:", np.round(mu, 5))
# translation mode ~ mu 0 ; Landau = smallest |mu| real nonzero other than translation
cosT = [float(abs(np.vdot(EV[:, i], tn)) / np.linalg.norm(EV[:, i])) for i in range(len(mu))]
res["floquet_cos_t"] = cosT
iL = [i for i in range(len(mu)) if abs(mu[i].imag) < 1e-6 and cosT[i] < 0.9]
res["landau_idx"] = iL[:1]
if iL:
    eL = EV[:, iL[0]].real; eL /= np.linalg.norm(eL)
    res["landau_mu"] = float(mu[iL[0]].real)
    res["cos_bordered_bottom_landau"] = [float(abs(Rv[:L, i] @ eL)) for i in range(3)]
    res["cos_bordered_bottom_t"] = [float(abs(Rv[:L, i] @ tn)) for i in range(3)]
    # amplitude proxy a = sum |k| c_k  (Landau scaling c_k ~ eps^|k|)
    a_full = gf.pack(np.abs(np.arange(-K, K + 1))[:, None, None] * c + 0j, -1).ravel().real
    a = vec_w(a_full, lo); a /= np.linalg.norm(a)
    res["cos_landau_amplitude_proxy"] = float(abs(eL @ a))
    # deflate Landau: add second border (column G eL, row eL^T), rank-2 bordered
    gcol = G @ eL; gcol /= max(np.linalg.norm(gcol), 1e-300)
    M2 = sp.bmat([[A, sp.csc_matrix(u[:, None]), sp.csc_matrix(gcol[:, None])],
                  [sp.csr_matrix(phi[None, :]), None, None], [sp.csr_matrix(eL[None, :]), None, None]], format="csc")
    s2, *_ = smallest_sv(M2, k=3)
    res["sig_bordered_landau_deflated"] = s2.tolist()
    log("Landau mu", res["landau_mu"], "cos(bottom sv, Landau)", res["cos_bordered_bottom_landau"],
        "cos(bottom, t)", res["cos_bordered_bottom_t"], "proxy cos", res["cos_landau_amplitude_proxy"],
        "deflated sigma", s2)
if Khi > Kc:
    hi = slots(Kc + 1, Khi)
    khi_out = list(range(Kc + 1, Khi + 1)); khi_in = list(range(-Khi, -Kc)) + list(range(Kc + 1, Khi + 1))
    Blh, _, _ = packed(lo, hi, klo, khi_in, blk)
    Bhl, _, _ = packed(hi, lo, khi_out, kin, blk)
    # D_h = the diagonal-harmonic (time-mean) part of the high block (q = 0 blocks only)
    Dh, _, _ = packed(hi, hi, khi_out, khi_in, lambda k, kp: blk(k, kp) if k == kp else sp.csr_matrix(blk(0, 0).shape))
    Hh, _, _ = packed(hi, hi, khi_out, khi_in, blk)     # full high block (harmonic-coupled)
    luD = spla.splu(Dh.tocsc(), permc_spec="COLAMD"); luH = spla.splu(Hh.tocsc(), permc_spec="COLAMD")
    nb = lambda B: float(spla.svds(B, k=1, return_singular_vectors=False)[0])
    res["norm_Blh"], res["norm_Bhl"] = nb(Blh), nb(Bhl)
    sD, *_ = smallest_sv(Dh, k=1); sH, *_ = smallest_sv(Hh, k=1)
    res["inv_Dh"], res["inv_Hh"] = float(1 / sD[0]), float(1 / sH[0])
    # per-k diagonal inverses
    perk = {}
    for k in range(Kc + 1, Khi + 1):
        sl = slots(k, k)
        Dk, _, _ = packed(sl, sl, [k], [-k, k], blk)
        sk, *_ = smallest_sv(Dk, k=1); perk[k] = float(1 / sk[0])
    res["inv_Dk"] = perk
    Lh = Dh.shape[0]
    Zb = lambda w: np.concatenate([w, [0.0]])
    def gam(luX):
        def mv(v):
            y = Bhl @ v[:L]
            z = Blh @ luX.solve(y)
            return lub.solve(np.concatenate([z, [0.0]]))
        op = spla.LinearOperator((L + 1, L + 1), matvec=mv, dtype=float)
        opT = None
        # 2-norm via svds of the composed operator (needs rmatvec)
        def rmv(w):
            z = lub.solve(w, trans="T")[:L]
            y = luX.solve(Blh.T @ z, trans="T")
            return np.concatenate([Bhl.T @ y, [0.0]])
        op = spla.LinearOperator((L + 1, L + 1), matvec=mv, rmatvec=rmv, dtype=float)
        sv = spla.svds(op, k=1, return_singular_vectors=False, tol=1e-6)[0]
        er = max(abs(spla.eigs(op, k=1, which="LM", return_eigenvectors=False, tol=1e-6)))
        return float(sv), float(er)
    res["gamma_D"], res["rho_D"] = gam(luD)
    res["gamma_H"], res["rho_H"] = gam(luH)
    log("||B_lh||", res["norm_Blh"], "||B_hl||", res["norm_Bhl"], "||D_h^-1||", res["inv_Dh"], "||H_h^-1||",
        res["inv_Hh"], "per-k", perk, "gamma(D)", res["gamma_D"], res["rho_D"], "gamma(H)", res["gamma_H"], res["rho_H"])
res["time"] = time.time() - T0
print("RESULT", json.dumps(res), flush=True)
