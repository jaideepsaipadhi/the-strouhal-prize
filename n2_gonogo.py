"""N2 go/no-go: resolvent of the linearisation about the TIME-MEAN flow, per time harmonic k, and the size of the
harmonic coupling induced by the oscillation.  q_k = ||L_k^{-1} C_+|| + ||L_k^{-1} C_-||  (C_± from harmonic ±1).
If max_k q_k < 1 the mean-flow block-diagonal preconditioner already gives Z1 < 1 (on this discretisation).
Discretisation = dns2.py (log-r FD4, theta collocation). Norm: area-weighted L2 (sqrt(r^2 ds dθ))."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, json
from dns2 import DNS
Nr, Nt, R = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
z = np.load(f'spin_{Nr}_{Nt}_{int(R)}.npz'); F = np.load(f'spin_{Nr}_{Nt}_{int(R)}_F.npy')
cl = F[:, 2]; t = F[:, 0]; zc = np.where((cl[:-1] < 0) & (cl[1:] >= 0))[0]
tz = t[zc] - cl[zc] * (t[zc + 1] - t[zc]) / (cl[zc + 1] - cl[zc]); T = (tz[-1] - tz[-11]) / 10; Om = 2 * np.pi / T
K = 32; n = int(round(T / 0.01)); dt = T / n; d = DNS(Nr, Nt, R, 60., dt); ph, wh = z['ph'], z['wh']; N = None
Sw, Sp = [], []
for k in range(n):
    ph, wh, N = d.step(ph, wh, N)
    if k % (n // K) == 0 and len(Sw) < K: Sw.append(d.phys(wh)); Sp.append(d.phys(ph))
Sw, Sp = np.array(Sw), np.array(Sp)
# time harmonics (convention f = sum_k c_k e^{i k Om t}); c_0 mean, c_1 first harmonic
cw = np.fft.fft(Sw, axis=0) / K; cp = np.fft.fft(Sp, axis=0) / K
w0, p0 = cw[0].real, cp[0].real; w1, p1 = np.conj(cw[1]), np.conj(cp[1])   # e^{+iΩt} coefficient
# ---- operators on the (r,θ) grid, unknown x = [omega; psi] (complex) ----
nr, nt = Nr, Nt; M = nr * nt
kth = np.fft.fftfreq(nt, 1 / nt)
Dth = np.real(np.fft.ifft(1j * kth[:, None] * np.fft.fft(np.eye(nt), axis=0), axis=0))   # spectral d/dθ
Dthth = np.real(np.fft.ifft(-(kth ** 2)[:, None] * np.fft.fft(np.eye(nt), axis=0), axis=0))
Ir, It = sp.eye(nr), sp.eye(nt)
Ds = sp.kron(d.D1, It); Dss = sp.kron(d.D2, It); Dt = sp.kron(Ir, sp.csr_matrix(Dth)); Dtt = sp.kron(Ir, sp.csr_matrix(Dthth))
e2 = sp.diags(np.repeat(np.exp(-2 * d.s), nt)); Lap = e2 @ (Dss + Dtt); nu = d.nu
diag = lambda a: sp.diags(np.asarray(a).ravel())
sig = diag(np.repeat(d.sig, nt))
def adv(pbar, wbar):   # linearised advection: u(ψbar)·∇ω + u(ψ)·∇ωbar   -> (block for ω, block for ψ)
    Aw = e2 @ (diag(Dt @ pbar.ravel()) @ Ds - diag(Ds @ pbar.ravel()) @ Dt)
    Ap = e2 @ (diag(Ds @ wbar.ravel()) @ Dt - diag(Dt @ wbar.ravel()) @ Ds)
    return Aw, Ap
Aw0, Ap0 = adv(p0, w0); Aw1, Ap1 = adv(p1, w1); Aw1c, Ap1c = adv(np.conj(p1), np.conj(w1))
# boundary rows: r index 0 (wall) and nr-1 (outer)
wall = np.arange(nt); outer = (nr - 1) * nt + np.arange(nt)
def rowmask(idx):
    m = np.ones(M); m[idx] = 0; return sp.diags(m)
Mi = rowmask(np.concatenate([wall, outer]))
# wall omega row: omega_0 + psi_ss(0) = 0 with quintic-fit weights (dns2.wc) ; outer: omega = 0, psi = 0
Wc = sp.lil_matrix((M, M))
for j in range(nt):
    for jj, c in enumerate(d.wc): Wc[j, (jj + 1) * nt + j] = c
Wc = Wc.tocsr()
Bo = sp.lil_matrix((M, M))
for i in np.concatenate([wall, outer]): Bo[i, i] = 1
Bo = Bo.tocsr()
def Lk(k):
    top_w = Mi @ (1j * k * Om * sp.eye(M) + Aw0 - nu * Lap + sig) + Bo
    top_p = Mi @ Ap0 + Wc
    bot_w = Mi @ sp.eye(M); bot_p = Mi @ Lap + Bo
    return sp.bmat([[top_w, top_p], [bot_w, bot_p]]).tocsc()
def Ck(Aw, Ap):
    return sp.bmat([[Mi @ Aw, Mi @ Ap], [None, sp.csr_matrix((M, M))]]).tocsr()
Cp, Cm = Ck(Aw1, Ap1), Ck(Aw1c, Ap1c)
# weights: area-weighted L2 on omega only (psi is slaved); W = diag(r^2 h dθ)^(1/2)
wv = np.sqrt(np.repeat(d.r ** 2, nt) * d.h * 2 * np.pi / nt)
Wfull = np.concatenate([wv, np.zeros(M)])
def opnorm(apply, apply_h, dim):
    A = spla.LinearOperator((dim, dim), matvec=lambda y: apply(np.ravel(y)), rmatvec=lambda y: apply_h(np.ravel(y)), dtype=complex)
    return spla.svds(A, k=1, tol=1e-3, return_singular_vectors=False)[0]
Pm = (Mi @ Lap + Bo).tocsc(); plu = spla.splu(Pm)
def full(om):        # state from omega: psi from Poisson (psi = 0 at wall and outer)
    b = -(Mi @ om); return np.concatenate([om, plu.solve(b.real)+1j*plu.solve(b.imag)])
res = {'T': T, 'Om': Om, 'amp1_rel': float(np.linalg.norm(w1) / np.linalg.norm(w0))}
for k in range(0, 5):
    L = Lk(k); lu = spla.splu(L)
    iw = np.concatenate([1 / wv, np.zeros(M)])      # map weighted-omega space -> full vector
    def inj(y): return full(y / wv)
    def prj(x): return x[:M] * wv
    def injh(y): x = np.zeros(2 * M, complex); x[:M] = y * wv; return x
    def prjh(x): return x[:M] / wv
    # ||L^{-1}|| (omega forcing -> omega), weighted
    injf = lambda y: np.concatenate([y / wv, np.zeros(M, complex)])
    Rn = opnorm(lambda y: prj(lu.solve(injf(y))), lambda y: prjh(lu.solve(injh(y), trans='H')), M)
    q = 0
    for C in (Cp, Cm):
        f = lambda y, C=C: prj(lu.solve(C @ inj(y)))
        def fh(y, C=C):
            g = C.conj().T @ lu.solve(injh(y), trans='H')        # adjoint of full(): om-part + Poisson adjoint on psi-part
            gp = plu.solve(g[M:].real, trans='T')+1j*plu.solve(g[M:].imag, trans='T'); om_adj = g[:M] - (Mi.T @ gp)
            return om_adj / wv
        q += opnorm(f, fh, M)
    res[k] = {'res_norm': float(Rn), 'q': float(q)}
    print(k, res[k], flush=True)
json.dump(res, open(f'n2_{Nr}_{Nt}.json', 'w'))
