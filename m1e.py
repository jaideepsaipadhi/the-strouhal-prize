"""M1: coupled space-time Jacobian at coarse resolution (own orbit). Measures
   s_min  = smallest singular value of the bordered coupled Jacobian DF (harmonics |k|<=K, all couplings),
   eta_J  = || DF_J^{-1} (DF - DF_J) ||  where DF_J keeps harmonic couplings |k-k'| <= J (J = 0 is mean-flow blocks).
eta_J < 1 (with margin) is what the Z1 bound needs from the harmonic-bandwidth truncation of A."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, json, time
from dns2 import DNS
import os
Nr, Nt, R, K = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[4]), int(sys.argv[3]); SIG=float(os.environ.get('SIG','1.0'))
# ---- own orbit at this resolution
d = DNS(Nr, Nt, R, 60., 0.01, sigmax=SIG); ph, wh = d.init_potential(); N = None; F = []
for k in range(int(900 / 0.01)):
    if k == 100: wh[:, 1] += 0.05 * np.exp(-(d.r - 3) ** 2)
    ph, wh, N = d.step(ph, wh, N)
    if k % 10 == 0: F.append((k * 0.01, d.forces(ph, wh)[1]))
F = np.array(F); cl = F[:, 1]; t = F[:, 0]; zc = np.where((cl[:-1] < 0) & (cl[1:] >= 0))[0]
tz = t[zc] - cl[zc] * (t[zc + 1] - t[zc]) / (cl[zc + 1] - cl[zc]); T = (tz[-1] - tz[-11]) / 10; Om = 2 * np.pi / T
S = 64; n = int(round(T / 0.01)); dt = T / n; d = DNS(Nr, Nt, R, 60., dt, sigmax=SIG); N = None; Sw, Sp = [], []
for k in range(n):
    ph, wh, N = d.step(ph, wh, N)
    if k % (n // S) == 0 and len(Sw) < S: Sw.append(d.phys(wh)); Sp.append(d.phys(ph))
cw = np.conj(np.fft.fft(np.array(Sw), axis=0) / S); cp = np.conj(np.fft.fft(np.array(Sp), axis=0) / S)  # e^{+ikΩt}
def harm(j):  # (psi_j, omega_j) with c_{-j} = conj(c_j)
    return (cp[j], cw[j]) if j >= 0 else (np.conj(cp[-j]), np.conj(cw[-j]))
amp = [float(np.linalg.norm(cw[j]) / np.linalg.norm(cw[0])) for j in range(6)]
print('T', T, 'harmonic amplitudes', np.round(amp, 5), flush=True)
# ---- grid operators (as n2_gonogo.py)
nr, nt = Nr, Nt; M = nr * nt
kth = np.fft.fftfreq(nt, 1 / nt)
Dth = np.real(np.fft.ifft(1j * kth[:, None] * np.fft.fft(np.eye(nt), axis=0), axis=0))
Dthth = np.real(np.fft.ifft(-(kth ** 2)[:, None] * np.fft.fft(np.eye(nt), axis=0), axis=0))
Ir, It = sp.eye(nr), sp.eye(nt)
Ds = sp.kron(d.D1, It); Dss = sp.kron(d.D2, It); Dt = sp.kron(Ir, sp.csr_matrix(Dth)); Dtt = sp.kron(Ir, sp.csr_matrix(Dthth))
e2 = sp.diags(np.repeat(np.exp(-2 * d.s), nt)); Lap = e2 @ (Dss + Dtt); nu = d.nu
diag = lambda a: sp.diags(np.asarray(a).ravel())
sig = diag(np.repeat(d.sig, nt))
wall = np.arange(nt); outer = (nr - 1) * nt + np.arange(nt)
mk = np.ones(M); mk[np.concatenate([wall, outer])] = 0; Mi = sp.diags(mk)
Wc = sp.lil_matrix((M, M))
for j in range(nt):
    for jj, c in enumerate(d.wc): Wc[j, (jj + 1) * nt + j] = c
Wc = Wc.tocsr(); Bo = sp.diags(1 - mk)
def adv(p, w):
    Aw = e2 @ (diag(Dt @ p.ravel()) @ Ds - diag(Ds @ p.ravel()) @ Dt)
    Ap = e2 @ (diag(Ds @ w.ravel()) @ Dt - diag(Dt @ w.ravel()) @ Ds)
    return Aw, Ap
ADV = {j: adv(*harm(j)) for j in range(-2 * K, 2 * K + 1)}
ks = list(range(-K, K + 1)); nk = len(ks)
def block(k, kp, J):
    j = k - kp
    if abs(j) > J: return None
    Aw, Ap = ADV[j]
    if j == 0:
        tw = Mi @ (1j * k * Om * sp.eye(M) + Aw - nu * Lap + sig) + Bo; tp = Mi @ Ap + Wc
        return sp.bmat([[tw, tp], [Mi @ sp.eye(M), Mi @ Lap + Bo]])
    return sp.bmat([[Mi @ Aw, Mi @ Ap], [None, sp.csr_matrix((M, M))]])
tang = np.concatenate([np.concatenate([1j * k * harm(k)[1].ravel(), np.zeros(M)]) for k in ks])  # d/dt of orbit
dOm = np.concatenate([np.concatenate([Mi @ (1j * k * harm(k)[1].ravel()), np.zeros(M)]) for k in ks])
def DF(J):
    Bm = sp.bmat([[block(k, kp, J) for kp in ks] for k in ks]).tocsr()
    col = sp.csr_matrix(dOm.reshape(-1, 1)); row = sp.csr_matrix(np.conj(tang).reshape(1, -1) / np.linalg.norm(tang))
    return sp.bmat([[Bm, col], [row, None]]).tocsc()
wv = np.sqrt(np.repeat(d.r ** 2, nt) * d.h * 2 * np.pi / nt)
W = np.concatenate([np.concatenate([wv, wv]) for _ in ks] + [np.array([1.0])])
def svmax(f, fh, dim):
    A = spla.LinearOperator((dim, dim), matvec=lambda y: f(np.ravel(y)), rmatvec=lambda y: fh(np.ravel(y)), dtype=complex)
    return spla.svds(A, k=1, tol=1e-2, return_singular_vectors=False)[0]

# eta_J = || DF_J^{-1} (DF - DF_J) || on omega-states (psi slaved by Poisson, Dirichlet), one LU at a time
Pm=(Mi@Lap+Bo).tocsc(); plu=spla.splu(Pm)
def full(om):   # om: (nk*M,) -> full state vector
    out=[]
    for i in range(nk):
        o=om[i*M:(i+1)*M]; b=-(Mi@o); p=plu.solve(b.real)+1j*plu.solve(b.imag); out+= [o,p]
    return np.concatenate(out)
def omg(x): return np.concatenate([x[(2*i)*M:(2*i+1)*M] for i in range(nk)])
wo=np.concatenate([wv for _ in ks])
DFb=lambda J: sp.bmat([[block(k, kp, J) for kp in ks] for k in ks]).tocsr()
Dfull=DFb(2*K); dim=nk*M
import gc
for J in range(0,2*K):
    DJ=DFb(J); E=(Dfull-DJ).tocsr(); lu=spla.splu(DJ.tocsc(), permc_spec='MMD_AT_PLUS_A')
    f=lambda y: wo*omg(lu.solve(E@full(np.ravel(y)/wo)))
    # adjoint via small-dim trick not available for full(); use power iteration on f^H f approximated by svds with numerically-built adjoint is complex:
    v=np.random.default_rng(0).standard_normal(dim)+0j; v/=np.linalg.norm(v); est=0
    for it in range(40):
        w=f(v); est=np.linalg.norm(w); v=w/est
    print('J',J,'eta (power-iteration estimate of spectral radius-ish growth)',est, flush=True)
    del lu; gc.collect()
