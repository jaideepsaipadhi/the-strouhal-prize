"""tr_coupled.py M  -- BORDERED, harmonic-COUPLED k in {0,+-1,+-2} core inverse about the real orbit.

Operator: the exact Newton Jacobian of the K = 2 Galerkin truncation at size 16,10,M,2, linearised about the real
orbit truncated to |k| <= 2, |m| <= M (x-bar harmonics q = k - k' with |q| <= 2 enter; q = 3, 4 are dropped by the
K = 2 product truncation), in gal_newton's Fix(S)-packed real coordinates, bordered by the Omega column and the
phase row (gal_jac.border).  Checked against gal_jac.jac_action (field rows) on random vectors.
Norms (velocity L2 over 1<r<100 and the period, Parseval; data L2 dual in the PDE rows, trace rows and the phase
datum = 0):
  cpl_b   : bordered coupled, all data                      cpl_b[k]: data restricted to harmonic k
  cpl_u   : same, UNbordered (J_pk alone)                   tm      : time-mean (q = 0 blocks only), unbordered
  dOm     : |delta Omega| per unit data (bordered)
Writes tr_coupled_M<M>.json.
"""
import sys, json, time, numpy as np, scipy.linalg as sl, scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, svds
import tr_common as T
gc, gf, gj = T.gc, T.gf, T.gj

M = int(sys.argv[1])
K = 2
t00 = time.time()
core, c, Om, size = T.load(M, K)
c = gf.P_S(gf.make_real(c), -1)
n, nm = core.n, 2 * M + 1
N = n * nm
gc.set_phase_ref(size, c)
x = gc.pack_x(c, Om)
lay = gf.fixS_layout(K, M, -1)
nl = lay["n"]
Npk = nl * n
U0 = gf.unpack(np.eye(nl), K, M, -1)                       # (5, nm, nl)
# pack probing: x_l = sum_e Pr[l,e] Re c_e + Pi[l,e] Im c_e,  e = (k_idx, m_idx)
E = np.eye(5 * nm).reshape(5, nm, 5 * nm)
Pr = gf.pack(E.astype(complex), -1)                         # (nl, 5nm)
Pi = gf.pack(1j * E, -1)
w_l = np.sum(np.abs(U0) ** 2, axis=(0, 1))
m_l = np.array([np.unique(np.abs(np.nonzero(np.abs(U0[:, :, l]).sum(0))[0] - M)) for l in range(nl)], dtype=object)
assert all(len(v) == 1 for v in m_l)
m_l = np.array([int(v[0]) for v in m_l])
k_l = np.array([int(np.unique(np.abs(np.nonzero(np.abs(U0[:, :, l]).sum(1))[0] - K))[0]) for l in range(nl)])
print("[tr_coupled] %s Npk=%d (nl=%d) Om=%.10f" % (size, Npk, nl, Om), flush=True)

Ci = [sp.kron(sp.csr_matrix(U0[K + kp]), sp.identity(n, format="csr"), format="csr") for kp in range(-K, K + 1)]
Jpk = np.zeros((Npk, Npk))
Jtm = np.zeros((Npk, Npk))
rows_of = {}                                               # packed row l -> (k_idx, m_idx, a_re, a_im)
for l in range(nl):
    e_r = np.nonzero(Pr[l])[0]; e_i = np.nonzero(Pi[l])[0]
    e = e_r[0] if len(e_r) else e_i[0]
    rows_of[l] = (e // nm, e % nm, Pr[l, e], Pi[l, e])
tb = 0.0
for kk in range(0, K + 1):                                 # output harmonics k = 0..2 (pack reads k >= 0 only)
    Rk = np.zeros((N, Npk), complex)
    Rt = np.zeros((N, Npk), complex)
    for kp in range(-K, K + 1):
        t = time.time()
        B = T.fast_block(core, c, Om, kk, kp)
        tb += time.time() - t
        C = Ci[kp + K]
        contrib = (C.T @ B.T).T                             # B @ C
        Rk += contrib
        if kp == kk:
            Rt += contrib
        del B, contrib
    for l, (ke, me, ar, ai) in rows_of.items():
        if ke != kk + K:
            continue
        sl_ = slice(me * n, (me + 1) * n)
        Jpk[l * n:(l + 1) * n] = ar * Rk[sl_].real + ai * Rk[sl_].imag
        Jtm[l * n:(l + 1) * n] = ar * Rt[sl_].real + ai * Rt[sl_].imag
    del Rk, Rt
    print("[tr_coupled] rows k=%d assembled (blocks %.0fs)" % (kk, tb), flush=True)

# check against gal_jac.jac_action
rng = np.random.default_rng(3)
chk = []
for _ in range(2):
    v = np.concatenate([rng.standard_normal(Npk), [0.0]])
    Jv = gj.jac_action(x, v, size)
    chk.append(np.linalg.norm(Jpk @ v[:-1] - Jv[:-1]) / np.linalg.norm(Jv[:-1]))
u, phi = gj.border(x, size)
u, phi = np.asarray(u).ravel()[:Npk], np.asarray(phi).ravel()[:Npk]
v = rng.standard_normal(Npk)
Jv = gj.jac_action(x, np.concatenate([v, [0.0]]), size)
chk_phi = abs(phi @ v - Jv[-1]) / (abs(Jv[-1]) + 1e-300)
print("[tr_coupled] check vs gal_jac.jac_action: field rows rel %.1e %.1e ; phase row rel %.1e" % (chk[0], chk[1], chk_phi), flush=True)

Su, SA = T.grams(core)
ti = np.asarray(core.basis.trace_idx)
keep = np.setdiff1d(np.arange(n), ti[:2])
Irows = np.concatenate([l * n + keep for l in range(nl)])
SuP = sp.block_diag([np.sqrt(w_l[l]) * Su[M + m_l[l]].real for l in range(nl)], format="csr")
SAP = sp.block_diag([SA[M + m_l[l]].real / np.sqrt(w_l[l]) for l in range(nl)], format="csr")
nI = SAP.shape[0]
kl_rows = np.concatenate([np.full(len(keep), k_l[l]) for l in range(nl)])
symm = max(np.abs(Su[M + m] - Su[M - m]).max() / np.abs(Su[M + m]).max() for m in range(1, M + 1))
print("[tr_coupled] Gram symmetry m<->-m: %.1e ; imag part of Su %.1e" % (symm, max(np.abs(s.imag).max() for s in Su)), flush=True)

res = {"size": size, "Npk": Npk, "check_jac": chk, "check_phase": chk_phi}


def norm_of(A, bordered, mask=None, tag=""):
    t = time.time()
    if bordered:
        Mb = np.zeros((Npk + 1, Npk + 1))
        Mb[:Npk, :Npk] = A; Mb[:Npk, Npk] = u; Mb[Npk, :Npk] = phi
    else:
        Mb = A.copy()
    lu = sl.lu_factor(Mb, overwrite_a=True, check_finite=False)
    del Mb
    Nt = Npk + (1 if bordered else 0)
    out = {}
    masks = {"all": np.ones(nI, bool)}
    if mask:
        for k in range(K + 1):
            masks[k] = kl_rows == k
    for key, mk in masks.items():
        def mv(g, mk=mk):
            g = np.ravel(g) * mk
            b = np.zeros(Nt); b[Irows] = SAP @ g
            return SuP @ sl.lu_solve(lu, b, check_finite=False)[:Npk]

        def rmv(y, mk=mk):
            z = np.zeros(Nt); z[:Npk] = SuP.T @ np.ravel(y)
            z = sl.lu_solve(lu, z, trans=1, check_finite=False)
            return (SAP.T @ z[Irows]) * mk
        op = LinearOperator((Npk, nI), matvec=mv, rmatvec=rmv, dtype=float)
        out[str(key)] = float(svds(op, k=1, which="LM", return_singular_vectors=False, tol=1e-6, maxiter=600)[0])
    if bordered:
        eo = np.zeros(Nt); eo[Npk] = 1.0
        z = sl.lu_solve(lu, eo, trans=1, check_finite=False)
        out["dOm"] = float(np.linalg.norm(SAP.T @ z[Irows]))
    print("[tr_coupled] M=%d %-6s %s  (%.0fs)" % (M, tag, json.dumps(out), time.time() - t), flush=True)
    return out


res["cpl_b"] = norm_of(Jpk, True, mask=True, tag="cpl_b")
res["cpl_u"] = norm_of(Jpk, False, tag="cpl_u")
res["tm"] = norm_of(Jtm, False, mask=True, tag="tm")
res["t_total"] = time.time() - t00
json.dump(res, open("tr_coupled_M%d.json" % M, "w"), indent=1)
print("[tr_coupled] done %.0fs" % res["t_total"], flush=True)
