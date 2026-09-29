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

# L2 indicator: growth of ||T^N x|| (T = -D0^{-1} E, D0 = mean-flow blocks, unbordered), full states (proper wall BCs)
DFb=lambda J: sp.bmat([[block(k, kp, J) for kp in ks] for k in ks]).tocsr()
D0=DFb(0); E=(DFb(2*K)-D0).tocsr()
lus=[spla.splu(sp.bmat([[block(k,k,0)]]).tocsc(), permc_spec='MMD_AT_PLUS_A') for k in ks]
def T(x):
    y=E@x; out=np.empty_like(y)
    for i,lu in enumerate(lus):
        sl=slice(2*M*i,2*M*(i+1)); b=y[sl]; out[sl]=-(lu.solve(b.real)+1j*lu.solve(b.imag)) if False else -lu.solve(b)
    return out

dim=2*M*nk
def TH(y):   # adjoint of T = -D0^{-1}E : -E^H D0^{-H}
    z=np.empty_like(y)
    for i,lu in enumerate(lus):
        sl=slice(2*M*i,2*M*(i+1)); z[sl]=lu.solve(y[sl],trans='H')
    return -(E.conj().T@z)
opR=spla.LinearOperator((dim,dim),matvec=lambda x: T(np.ravel(x).astype(complex)),dtype=complex)
opL=spla.LinearOperator((dim,dim),matvec=lambda x: TH(np.ravel(x).astype(complex)),dtype=complex)
r=4
lr,V=spla.eigs(opR,k=r,which='LM',tol=1e-8); ll,Wv=spla.eigs(opL,k=r,which='LM',tol=1e-8)
# match left/right by eigenvalue (left eigs are conj)
Wv=Wv[:,[int(np.argmin(abs(np.conj(ll)-l))) for l in lr]]
Wv=Wv@np.linalg.inv(Wv.conj().T@V).conj().T     # biorthonormal: W^H V = I
print('eigs used',np.round(lr,4))
TV=np.column_stack([T(V[:,i]) for i in range(r)])
res=np.linalg.norm(TV-V@np.diag(lr))/np.linalg.norm(TV); print('delta_P (relative invariance residual)',res)
print('cond of basis ||W||*||V||', np.linalg.norm(Wv,2)*np.linalg.norm(V,2))
Q=lambda x: x-V@(Wv.conj().T@x)
wo=np.concatenate([np.concatenate([wv,np.zeros(M)]) for _ in ks]); nrm=lambda x: np.linalg.norm(wo*x)
rng=np.random.default_rng(2); worst=np.zeros(41)
for trial in range(6):
    x=Q(T(rng.standard_normal(dim)+1j*rng.standard_normal(dim))); n0=nrm(x); g=[1.0]
    for N in range(1,41): x=Q(T(Q(x))); g.append(nrm(x)/n0)
    worst=np.maximum(worst,g)
print('max ||(QTQ)^N x||/||x||, N=0..40:'); print(np.array2string(worst,precision=4))
k=np.arange(20,41); sl=np.polyfit(k,np.log(worst[20:41]+1e-300),1)[0]
print('fitted decay rate per step', np.exp(sl), ' transient peak', worst.max())
