"""517 follow-up: linearised vorticity integrator in gal's OWN radial element basis (C^2, degree p) on [1, RO], Galerkin in the stream function.
Weak form (test phi in the same space, psi = psi_r = 0 at r = 1 and r = RO):  Mass psi_t = -nu A psi - <N(psi, t), phi>,
  Mass = int (psi' phi' + m^2/r^2 psi phi) r dr,  A = int Lap_m psi Lap_m phi r dr,  N = U.grad(omega) + u.grad(Omega_bar),  omega = -Lap psi.
Background U, grad Omega_bar: exact per angular mode at the quadrature radii (gal + base + lift), as integ4.
Time: IMEX SDC (Gauss-Lobatto, LU-trick), as integ3. Defect: STRONG residual omega_t - nu Lap omega + N at quadrature points (off any node), relative L2.
usage: integ5.py orb size liftfine   env RO MM NTG KO H M K NSTEP QG"""
import os, sys, numpy as np, time, scipy.linalg as sla
from numpy.polynomial import legendre as L
here = os.path.dirname(os.path.abspath(__file__))
orb, size, lf = sys.argv[1:4]
os.environ.update(GAL_R=os.environ.get('GAL_R', '100'), ORB=orb, SIZE=size)
if lf != 'none': os.environ['GAL_WAKELIFT_FINE'] = lf
else: os.environ.pop('GAL_WAKELIFT_FINE', None)
g = {'__file__': os.path.join(here, 'w_s1.py')}; exec(open(os.path.join(here, 'w_s1.py')).read().split('F = sample_chunked')[0], g)
core, c_, mv, KG = g['core'], g['c'], g['mv'], g['K']; B = core.basis
RO = float(os.environ.get('RO', 14.0)); MM = int(os.environ.get('MM', 128)); NTG = int(os.environ.get('NTG', 768)); KO = int(os.environ.get('KO', 10))
H = float(os.environ.get('H', 0.04)); M = int(os.environ.get('M', 5)); K = int(os.environ.get('K', 10)); QG = int(os.environ.get('QG', 16)); nu = 0.04
Om = float(np.load(orb)['x'][-1])
els = [e for e in B.elems if e[1] <= RO + 1e-9]; xq, wq = L.leggauss(QG)
if os.environ.get('GRADE'):   # 518: perturbation basis on a mesh graded toward the Dirichlet cut RO (outflow layer nu/U ~ 0.04)
    sys.path.insert(0, os.path.join(here, '..', 'gal')); import gal_basis as _gb
    hmin = float(os.environ.get('HMIN', 0.01)); r0 = els[-1][0]; cuts = [RO]; h = hmin
    while cuts[-1] - h > r0 + 1e-9 and h < (RO - r0) / 2: cuts.append(cuts[-1] - h); h *= 2
    nodes = sorted(set([e[0] for e in els] + cuts)); els = list(zip(nodes[:-1], nodes[1:]))
    B = _gb.RadialBasis(els, int(os.environ.get('PG', 10)))
if os.environ.get('RREF'):   # 550: uniform refinement of the perturbation radial basis (element size <= RREF), degree PG
    sys.path.insert(0, os.path.join(here, '..', 'gal')); import gal_basis as _gb
    hm = float(os.environ['RREF']); nel = []
    for a_, b_ in els:
        k_ = max(1, int(np.ceil((b_ - a_) / hm))); e_ = np.linspace(a_, b_, k_ + 1); nel += list(zip(e_[:-1], e_[1:]))
    if os.environ.get('RWALL'):   # extra grading at the wall
        a0, b0 = nel[0]; g_ = [a0] + list(a0 + (b0 - a0) * np.array([0.1, 0.3, 0.6])) + [b0]; nel = list(zip(g_[:-1], g_[1:])) + nel[1:]
    els = nel; B = _gb.RadialBasis(els, int(os.environ.get('PG', 8)))
rq = np.concatenate([(a + b) / 2 + (b - a) / 2 * xq for a, b in els]); wr = np.concatenate([(b - a) / 2 * wq for a, b in els]) * rq   # r dr weights
Bd = [np.asarray(B.eval(rq, d)) for d in range(4)]
if Bd[0].shape[0] != len(rq): Bd = [b.T for b in Bd]                   # (nq, n)
# dofs: nonzero on [1, RO], psi(RO) = psi_r(RO) = 0
Bend = [np.asarray(B.eval(np.array([RO - 1e-12]), d)).reshape(-1) for d in range(2)]
_bcR = os.environ.get('BCR', 'dir')   # 'dir': psi = psi_r = 0 at RO ; 'nat1': psi = 0 only (psi_r free: natural condition on omega)
keep = np.where((np.abs(Bd[0]).max(0) + np.abs(Bd[2]).max(0) > 1e-14) & (((np.abs(Bend[0]) < 1e-10) & ((np.abs(Bend[1]) < 1e-10) | (_bcR == 'nat1'))) | (_bcR in ('lap', 'm0free', 'allfree', 'ext'))))[0]
Bd = [b[:, keep] for b in Bd]; nb = len(keep); ri = 1 / rq
ms = np.arange(MM + 1)
print('elements %d (r <= %g), dofs per m %d, quad radii %d' % (len(els), RO, nb, len(rq)), flush=True)
def lapB(m): return Bd[2] + Bd[1] * ri[:, None] - m * m * Bd[0] * ri[:, None] ** 2
MAS, AA = {}, {}
for m in ms:
    MAS[m] = (Bd[1] * wr[:, None]).T @ Bd[1] + m * m * (Bd[0] * (wr * ri ** 2)[:, None]).T @ Bd[0]
    Lb = lapB(m); AA[m] = (Lb * wr[:, None]).T @ Lb
# background (exact per mode at rq) on the NTG grid, per time harmonic
t0 = time.time(); HT = {}
ps = [np.tensordot(c_, core.basis.eval(rq, dd), axes=([2], [1])) for dd in range(4)]
ur_, ut_, z_, z1_ = core._derive(ps, rq); zt_ = 1j * mv[None, :, None] * z_ / rq
br, bt, bz, bz1 = core.base_fields(rq); ur_[KG] += br[KG]; ut_[KG] += bt[KG]; z1_[KG] += bz1[KG]; zt_[KG] += 1j * mv[:, None] * bz[KG] / rq
Lf = g['_LIFTF']
if Lf is not None:
    p0, p1, p2, p3 = Lf.fields(rq); mL = np.arange(-Lf.ML, Lf.ML + 1).astype(float)
    lur = 1j * mL[None, :, None] * p0 * ri; lut = -p1; lz = -(p2 + p1 * ri - mL[None, :, None] ** 2 * p0 * ri ** 2)
    lz1 = -(p3 + p2 * ri - p1 * ri ** 2 - mL[None, :, None] ** 2 * p1 * ri ** 2 + 2 * mL[None, :, None] ** 2 * p0 * ri ** 3); lzt = 1j * mL[None, :, None] * lz * ri
for k in range(-KO, KO + 1):
    A = np.zeros((4, NTG, len(rq)), complex)
    for j, F in enumerate((ur_, ut_, z1_, zt_)): A[j][np.mod(mv.astype(int), NTG)] += F[k + KG]
    if Lf is not None and abs(k) <= Lf.KW:
        for j, F in enumerate((lur, lut, lz1, lzt)): A[j][np.mod(mL.astype(int), NTG)] += F[k + Lf.KW]
    HT[k] = (np.fft.ifft(A, axis=1) * NTG).transpose(0, 2, 1)       # (4, r, theta)
print('background in %.1fs' % (time.time() - t0), flush=True)
def bg(t): return [sum((HT[k][j] * np.exp(1j * k * Om * t)).real for k in HT) for j in range(4)]
def to_phys(C): return np.fft.irfft(np.pad(C, ((0, 0), (0, NTG // 2 + 1 - C.shape[1]))) * NTG, NTG, axis=1)
def to_modes(F): return np.fft.rfft(F, axis=1)[:, :MM + 1] / NTG
def fields(y):   # y (nb, MM+1) -> psi derivs at rq per m
    P = [Bd[d] @ y for d in range(4)]; m2 = (ms ** 2)[None, :]
    om = -(P[2] + P[1] * ri[:, None] - m2 * P[0] * ri[:, None] ** 2)
    omr = -(P[3] + P[2] * ri[:, None] - P[1] * ri[:, None] ** 2 - m2 * P[1] * ri[:, None] ** 2 + 2 * m2 * P[0] * ri[:, None] ** 3)
    return P, om, omr
def Nmodes(y, t):
    P, om, omr = fields(y); Ur, Ut, Or, Ot = bg(t)
    N = Ur * to_phys(omr) + Ut * to_phys(1j * ms * om * ri[:, None]) + to_phys(1j * ms * P[0] * ri[:, None]) * Or + (-to_phys(P[1])) * Ot
    return to_modes(N)
def proj(Nm):   # <N, phi_n> per m
    return (Bd[0] * wr[:, None]).T @ Nm
def Fexp(y, t):   # M^-1 (-<N>)
    b = -proj(Nmodes(y, t)); return np.stack([sla.lu_solve(MLU[m], b[:, m]) for m in ms], 1)
def Fimp(y): return np.stack([sla.lu_solve(MLU[m], -nu * AA[m] @ y[:, m]) for m in ms], 1)
if os.environ.get('VSPONGE'):   # 522: Rayleigh friction on the perturbation VELOCITY, -sigma(r) u, in an outer annulus: kinetic-energy dissipative, folded into A (implicit)
    _s0 = float(os.environ['VSPONGE']); _r0 = float(os.environ.get('VSR0', RO - 12)); sig = _s0 * np.clip((rq - _r0) / (RO - _r0), 0, None) ** 2
    for m in ms: AA[m] = AA[m] + ((Bd[1] * (wr * sig)[:, None]).T @ Bd[1] + m * m * (Bd[0] * (wr * sig * ri ** 2)[:, None]).T @ Bd[0]) / nu
    print('velocity sponge %g on [%g, %g]' % (_s0, _r0, RO), flush=True)
TT = {}
if _bcR == 'ext':   # 522: exterior potential match. m>=1: psi_r(RO) = -m psi/RO (constraint), Mass += m v0 v0^T (exterior KE), A += m v0 lapRO^T (viscous bdry term, omega_r = 0)
    v0 = Bend[0][keep]; v1 = Bend[1][keep]; B2e = np.asarray(B.eval(np.array([RO - 1e-12]), 2)).reshape(-1)[keep]
    for m in ms:
        if m == 0:
            if os.environ.get('M0CIRC'):   # 566: m=0 exact exterior closure. Perturbation circulation at RO is conserved (Kelvin; irrotational exterior), = 0 for data with no circulation: psi_r(RO) = 0
                Uq, Sq, Vt = np.linalg.svd(v1[None, :]); T_ = Vt[1:].T; TT[m] = (T_, T_.T @ MAS[m] @ T_, T_.T @ AA[m] @ T_)
            else: TT[m] = (np.eye(nb), MAS[m], AA[m])
            continue
        lapR = B2e + v1 / RO - m * m * v0 / RO ** 2
        MAS[m] = MAS[m] + m * np.outer(v0, v0); AA[m] = AA[m] + m * np.outer(v0, lapR)
        Uq, Sq, Vt = np.linalg.svd((v1 + m / RO * v0)[None, :]); T_ = Vt[1:].T
        TT[m] = (T_, T_.T @ MAS[m] @ T_, T_.T @ AA[m] @ T_)
if _bcR == 'allfree':
    for m in ms: TT[m] = (np.eye(nb), MAS[m], AA[m])
if _bcR == 'm0free':   # 519: m = 0 fully natural at RO (no artificial circulation constraint); m >= 1: psi(RO) = 0 (as nat1)
    v0 = Bend[0][keep]
    for m in ms:
        if m == 0: T_ = np.eye(nb)
        else: Uq, Sq, Vt = np.linalg.svd(v0[None, :]); T_ = Vt[1:].T
        TT[m] = (T_, T_.T @ MAS[m] @ T_, T_.T @ AA[m] @ T_)
    _bcR_exp = 'lap'
if _bcR == 'lap':
    v0 = Bend[0][keep]; v1 = Bend[1][keep]
    for m in ms:   # null space of the single constraint c . (v1 + m/RO v0) = 0
        a = v1 + m / RO * v0; Uq, Sq, Vt = np.linalg.svd(a[None, :]); TT[m] = Vt[1:].T
    def _red(Mf, m): return TT[m].T @ Mf @ TT[m]
    for m in ms:
        MAS[m] = MAS[m] + m * np.outer(v0, v0)   # exterior potential-flow energy m |psi(RO)|^2 (global kinetic energy)
        T_ = TT[m]; MAS_r = _red(MAS[m], m); AA_r = _red(AA[m], m)
        TT[m] = (T_, MAS_r, AA_r)
MLU = {m: sla.lu_factor(MAS[m]) for m in ms} if _bcR not in ('lap', 'm0free', 'allfree', 'ext') else None
# SDC machinery (integ3)
x = np.r_[-1, np.sort(np.real(L.legroots(L.legder([0] * (M - 1) + [1])))), 1]; tau = (x + 1) / 2; V = np.vander(tau, M, increasing=True)
def lagr_int(a, b): P_ = np.linalg.inv(V); pw = np.arange(1, M + 1); return ((b ** pw - a ** pw) / pw) @ P_
Q = np.array([lagr_int(0.0, tau[m]) for m in range(M)]); P_, L_, U_ = sla.lu(Q[1:, 1:].T); QD = np.zeros((M, M)); QD[1:, 1:] = U_.T
QE = np.zeros((M, M))
for m in range(1, M):
    for j in range(m): QE[m, j] = tau[j + 1] - tau[j]
SOL = {}
def implicit(r_, d):   # solve y - d*Fimp(y) = r_  <=>  (Mass + d nu A) y = Mass r_
    if d not in SOL: SOL[d] = {m: sla.lu_factor(MAS[m] + d * nu * AA[m]) for m in ms}
    return np.stack([sla.lu_solve(SOL[d][m], MAS[m] @ r_[:, m]) for m in ms], 1)
def step(y0, t0):
    W = [y0]
    for m in range(M - 1): d = round(H * (tau[m + 1] - tau[m]), 14); W.append(implicit(W[m] + d * Fexp(W[m], t0 + tau[m] * H), d))
    for kk in range(K):
        LI = [Fimp(w) for w in W]; NE = [Fexp(w, t0 + tau[m] * H) for m, w in enumerate(W)]; Fk = [a + b for a, b in zip(LI, NE)]
        Wn = [y0]; LIn = [LI[0]]; NEn = [NE[0]]
        for m in range(1, M):
            r_ = y0 + H * sum(Q[m, j] * Fk[j] for j in range(M))
            r_ = r_ + H * sum(QD[m, j] * (LIn[j] - LI[j]) for j in range(1, m)) - H * QD[m, m] * LI[m]
            r_ = r_ + H * sum(QE[m, j] * (NEn[j] - NE[j]) for j in range(m))
            d = round(H * QD[m, m], 14); Wm = implicit(r_, d); Wn.append(Wm); LIn.append(Fimp(Wm)); NEn.append(Fexp(Wm, t0 + tau[m] * H))
        W = Wn
    return W
def poly(W, s):
    l = np.array([np.prod([(s - tau[k]) / (tau[j] - tau[k]) for k in range(M) if k != j]) for j in range(M)])
    dl = np.array([sum(np.prod([(s - tau[k]) / (tau[j] - tau[k]) for k in range(M) if k not in (j, i)]) / (tau[j] - tau[i]) for i in range(M) if i != j) for j in range(M)])
    return sum(l[j] * W[j] for j in range(M)), sum(dl[j] * W[j] for j in range(M)) / H
def strong_defect(y, yd, t):
    P, om, omr = fields(y); _, omd, _ = fields(yd)
    # Lap omega needs psi'''': finite-free route via omega derivatives from basis d<=3 is not enough -> use Lap omega = -Lap^2 psi with d=4 basis
    B4 = np.asarray(B.eval(rq, 4)); B4 = B4 if B4.shape[0] == len(rq) else B4.T; P4 = B4[:, keep] @ y; m2 = (ms ** 2)[None, :]
    # Lap^2 psi = psi'''' + 2 psi'''/r - psi''/r^2 + psi'/r^3 - 2 m^2 (psi''/r^2 - psi'/r^3 + ... ) ; use omega directly:
    omrr = -(P4 + P[3] * ri[:, None] - 2 * P[2] * ri[:, None] ** 2 + 2 * P[1] * ri[:, None] ** 3
             - m2 * (P[2] * ri[:, None] ** 2 - 4 * P[1] * ri[:, None] ** 3 + 6 * P[0] * ri[:, None] ** 4))
    lap_om = omrr + omr * ri[:, None] - m2 * om * ri[:, None] ** 2
    d = omd - nu * lap_om + Nmodes(y, t)
    return d, omd
def n2(Cm):   # L2 over (r, theta) from rfft-mode array (r, m>=0) with factor 2 for m>0
    f = np.ones(MM + 1) * 2; f[0] = 1; return ((np.abs(Cm) ** 2 * f[None, :]).sum(1) * 2 * np.pi * wr).sum()
def export_bdry(path):   # 522: boundary data for the inflow penalty: v0, v1, B2 at RO (nb each), RO, and U_r(RO, theta) time harmonics (real form k = 0..KO)
    rR = np.array([RO - 1e-12]); v0_ = np.asarray(B.eval(rR, 0)).reshape(-1)[keep]; v1_ = np.asarray(B.eval(rR, 1)).reshape(-1)[keep]; b2_ = np.asarray(B.eval(rR, 2)).reshape(-1)[keep]
    psR = [np.tensordot(c_, core.basis.eval(rR, dd), axes=([2], [1])) for dd in range(4)]
    ur_R, _, _, _ = core._derive(psR, rR); br_, _, _, _ = core.base_fields(rR); ur_R[KG] += br_[KG]
    with open(path, 'wb') as fh:
        np.array([nb], dtype=np.int64).tofile(fh); np.r_[v0_, v1_, b2_, RO].astype(float).tofile(fh)
        for k in range(KO + 1):
            A = np.zeros(NTG, complex); Am = np.zeros(NTG, complex)
            A[np.mod(mv.astype(int), NTG)] += ur_R[k + KG][:, 0]; Am[np.mod(mv.astype(int), NTG)] += ur_R[-k + KG][:, 0]
            P = np.fft.ifft(A) * NTG + (np.conj(np.fft.ifft(Am) * NTG) if k > 0 else 0)
            P.real.astype(float).tofile(fh); P.imag.astype(float).tofile(fh)
    print('boundary data exported', path, flush=True)
def export(path, y0, nst):   # 518: dump everything the C stepper (integ5c.c) needs; little-endian doubles
    ds = sorted(set([round(H * (tau[m + 1] - tau[m]), 14) for m in range(M - 1)] + [round(H * QD[m, m], 14) for m in range(1, M)]))
    hdr = np.array([nb, len(rq), MM, NTG, KO, M, K, nst, len(ds)], dtype=np.int64)
    with open(path, 'wb') as fh:
        hdr.tofile(fh); np.array([Om, nu, H], float).tofile(fh); tau.astype(float).tofile(fh); Q.astype(float).tofile(fh); QD.astype(float).tofile(fh); QE.astype(float).tofile(fh)
        np.array(ds, float).tofile(fh); ri.astype(float).tofile(fh)
        for d in range(4): np.ascontiguousarray(Bd[d], float).tofile(fh)                      # (nq, nb)
        np.ascontiguousarray((Bd[0] * wr[:, None]).T, float).tofile(fh)                      # proj (nb, nq)
        for m in ms:
            if _bcR in ('lap', 'm0free', 'allfree', 'ext'):
                T_, Mr, Ar = TT[m]; Mi = T_ @ np.linalg.inv(Mr) @ T_.T; Mi.tofile(fh); (-nu * Mi @ AA[m]).tofile(fh)
                for d in ds: (T_ @ np.linalg.solve(Mr + d * nu * Ar, T_.T @ MAS[m])).tofile(fh)
            else:
                Mi = np.linalg.inv(MAS[m]); Mi.tofile(fh); (-nu * Mi @ AA[m]).tofile(fh)
                for d in ds: np.linalg.solve(MAS[m] + d * nu * AA[m], MAS[m]).tofile(fh)
        for k in range(KO + 1):   # background real time-harmonic form: bg = sum_k Re(HT_k e^{ik Om t}); store HT_k + conj-partner folded: C_k (k>=1) as 2*HT_k for k>0 combined with -k
            for j in range(4):
                A = HT[k][j] + (np.conj(HT[-k][j]) if k > 0 else 0) * 0   # keep exact: use Re(HT_k e) + Re(HT_-k e^-) = Re((HT_k + conj(HT_-k)) e)
                A = HT[k][j] + (np.conj(HT[-k][j]) if k > 0 else 0)
                np.ascontiguousarray(A.real, float).tofile(fh); np.ascontiguousarray(A.imag, float).tofile(fh)
        np.ascontiguousarray(y0.real, float).tofile(fh); np.ascontiguousarray(y0.imag, float).tofile(fh)
    print('exported', path, 'd values', ds, flush=True)
def export2(path, y0, nst):   # 519: banded variant for integ6c: dofs permuted by support; per m dense Mass, A (+ constraint index); C factors banded SPD itself
    ds = sorted(set([round(H * (tau[m + 1] - tau[m]), 14) for m in range(M - 1)] + [round(H * QD[m, m], 14) for m in range(1, M)]))
    supp = np.array([rq[np.abs(Bd[0][:, j]) + np.abs(Bd[2][:, j]) > 0].min() for j in range(nb)]); perm = np.argsort(supp, kind='stable')
    v0 = Bend[0][keep]; iv0 = int(np.argmax(np.abs(v0))); assert np.sum(np.abs(v0) > 1e-12) == 1, 'v0 not a single vertex function'
    ip = int(np.where(perm == iv0)[0][0])
    kb = max(int(np.max(np.abs(np.subtract.outer(np.arange(nb), np.arange(nb)))[(np.abs(MAS[ms[-1]][np.ix_(perm, perm)]) + np.abs(AA[ms[-1]][np.ix_(perm, perm)])) > 0])), 1)
    hdr = np.array([nb, len(rq), MM, NTG, KO, M, K, nst, len(ds), kb], dtype=np.int64)
    with open(path, 'wb') as fh:
        hdr.tofile(fh); np.array([Om, nu, H], float).tofile(fh); tau.astype(float).tofile(fh); Q.astype(float).tofile(fh); QD.astype(float).tofile(fh); QE.astype(float).tofile(fh)
        np.array(ds, float).tofile(fh); ri.astype(float).tofile(fh)
        for d in range(4): np.ascontiguousarray(Bd[d][:, perm], float).tofile(fh)
        np.ascontiguousarray((Bd[0][:, perm] * wr[:, None]).T, float).tofile(fh)
        cid = np.array([(-1 if (m == 0 and _bcR == 'm0free') or _bcR in ('nat1', 'dir', 'allfree') else ip) for m in ms], dtype=np.int64); cid.tofile(fh)
        for m in ms:
            np.ascontiguousarray(MAS[m][np.ix_(perm, perm)], float).tofile(fh); np.ascontiguousarray(AA[m][np.ix_(perm, perm)], float).tofile(fh)
        for k in range(KO + 1):
            for j in range(4):
                A = HT[k][j] + (np.conj(HT[-k][j]) if k > 0 else 0)
                np.ascontiguousarray(A.real, float).tofile(fh); np.ascontiguousarray(A.imag, float).tofile(fh)
        y0p = y0[perm]; np.ascontiguousarray(y0p.real, float).tofile(fh); np.ascontiguousarray(y0p.imag, float).tofile(fh)
    np.save(path + '.perm.npy', perm); print('exported2', path, 'kb', kb, 'd values', len(ds), flush=True)
def export_force(path, NTT=44):   # 519: orbit strong vorticity residual r_w(t, r, theta) at rq, as time harmonics of its theta-modes m <= MM
    t0_ = time.time(); P = [np.tensordot(c_, core.basis.eval(rq, dd), axes=([2], [1])) for dd in range(5)]
    m2 = (mv ** 2)[None, :, None]; r_ = rq[None, None, :]
    W0 = -(P[2] + P[1] / r_ - m2 * P[0] / r_ ** 2)
    Wr = -(P[3] + P[2] / r_ - P[1] / r_ ** 2 - m2 * P[1] / r_ ** 2 + 2 * m2 * P[0] / r_ ** 3)
    Wrr = -(P[4] + P[3] / r_ - 2 * P[2] / r_ ** 2 + 2 * P[1] / r_ ** 3 - m2 * (P[2] / r_ ** 2 - 4 * P[1] / r_ ** 3 + 6 * P[0] / r_ ** 4))
    LW = Wrr + Wr / r_ - m2 * W0 / r_ ** 2                       # (2K+1, 2M+1, nq), base flow has zero vorticity
    tt_ = 2 * np.pi * np.arange(NTT) / (NTT * Om); kk = np.arange(-KG, KG + 1)
    def phys_t(C):   # (k, m, q) -> (t, q, theta)
        out = np.zeros((NTT, len(rq), NTG))
        for it, t in enumerate(tt_):
            Ck = (C * np.exp(1j * kk * Om * t)[:, None, None]).sum(0)    # (m, q)
            A = np.zeros((NTG, len(rq)), complex); A[np.mod(mv.astype(int), NTG)] = Ck; out[it] = (np.fft.ifft(A, axis=0) * NTG).real.T
        return out
    Wt = phys_t(1j * kk[:, None, None] * Om * W0); Wph = phys_t(W0); LWp = phys_t(LW)
    U = [np.stack([bg(t)[j] for t in tt_]) for j in range(4)]     # Ur, Ut, Wr_total, Wth/r total  (t, q, theta)
    res = Wt + U[0] * U[2] + U[1] * U[3] - nu * LWp                  # strong residual r_w
    Rm = np.fft.rfft(res, axis=2)[:, :, :MM + 1] / NTG               # (t, q, m)
    Rk = np.fft.fft(Rm, axis=0) / NTT                                # (k, q, m), k = fftfreq order
    kf = np.fft.fftfreq(NTT, 1 / NTT).astype(np.int64)
    _z = getattr(core, 'zone', None); Mb_r = np.where((_z is not None) & (rq < (_z.r_d if _z is not None else 0)), (_z.M_in if _z is not None else 0), core.M)
    tested = (np.arange(MM + 1)[None, :] <= Mb_r[:, None]) & (np.abs(kf)[:, None, None] <= KG)   # (k, q, m)
    print('  zone: r_d %s M_in %s ; tested-band share of |r_w|^2 %.3f' % (getattr(_z, 'r_d', None), getattr(_z, 'M_in', None), (np.abs(Rk[tested]) ** 2).sum() / (np.abs(Rk) ** 2).sum()), flush=True)
    fm = os.environ.get('FMASK')
    if fm == 'tail': Rk = np.where(tested, 0, Rk)
    elif fm == 'band': Rk = np.where(tested, Rk, 0)
    if os.environ.get('FSECT'):
        Rt = np.fft.ifft(Rk, axis=0) * NTT; ph = np.fft.irfft(np.pad(Rt, ((0, 0), (0, 0), (0, NTG // 2 + 1 - (MM + 1)))) * NTG, NTG, axis=2)   # (t, q, theta)
        th_ = 2 * np.pi * np.arange(NTG) / NTG; a_ = np.abs(np.angle(np.exp(1j * th_))); e2 = (ph ** 2).mean(0) * wr[:, None]; tot = e2.sum()
        for nm, msk in (('wake', a_ < 0.35), ('lateral', (a_ >= 0.35) & (a_ < 2.1)), ('upstream', a_ >= 2.1)): print('   forcing L2^2 share %s %.3f' % (nm, e2[:, msk].sum() / tot), flush=True)
    Pw_ = (Bd[0] * wr[:, None]).T; Tm = np.fft.fft(np.fft.rfft(Wt, axis=2)[:, :, :MM + 1] / NTG, axis=0) / NTT
    for lab, sl in (('m<=128', slice(0, 129)), ('m>128', slice(129, MM + 1))):
        a = np.sqrt(sum((np.abs(Pw_ @ Rk[j][:, sl]) ** 2).sum() for j in range(NTT))); b_ = np.sqrt(sum((np.abs(Pw_ @ Tm[j][:, sl]) ** 2).sum() for j in range(NTT)))
        print('  weak projection %s: |<r_w,phi>| %.3e  vs |<w_t,phi>| %.3e  ratio %.2e' % (lab, a, b_, a / max(b_, 1e-300)), flush=True)
    for rlo, rhi in ((1, 1.5), (1.5, 5), (5, 20), (20, 36.1)):
        sel = (rq >= rlo) & (rq < rhi); print('  strong r_w L2 r %.1f-%.1f: %.3e' % (rlo, rhi, np.sqrt(((np.abs(Rk[:, sel]) ** 2).sum(0) * (2 * np.pi * wr[sel])[:, None]).sum())), flush=True)
    with open(path, 'wb') as fh:
        np.array([NTT, len(rq), MM + 1], dtype=np.int64).tofile(fh); kf.tofile(fh)
        for j in range(NTT): np.ascontiguousarray(Rk[j].real, float).tofile(fh); np.ascontiguousarray(Rk[j].imag, float).tofile(fh)
    f2 = np.ones(MM + 1) * 2; f2[0] = 1
    print('force exported in %.0fs; |r_w| L2 (time-mean, r<=RO) %.3e ; m>128 part %.3e' % (time.time() - t0_, np.sqrt(((np.abs(Rk) ** 2).sum(0) * f2 * (2 * np.pi * wr)[:, None]).sum()), np.sqrt(((np.abs(Rk[:, :, 129:]) ** 2).sum(0) * f2[129:] * (2 * np.pi * wr)[:, None]).sum())), flush=True)
if __name__ == '__main__':
    if os.environ.get('INIT', 'smooth') == 'smooth':   # smooth data: psi0 = (r-1)^2 (RO-r)^2 exp(-(r-3)^2/2) * exp(-m/6), LSQ onto the basis
        prof = (rq - 1) ** 2 * np.clip(7 - rq, 0, None) ** 4 * np.exp(-(rq - 3) ** 2 / 2) / 1000   # 519: data supported in r < 7, same for every RO
        co, *_ = np.linalg.lstsq(Bd[0] * np.sqrt(wr)[:, None], prof * np.sqrt(wr), rcond=None)
        y = (co[:, None] * np.exp(-ms / 6.0)[None, :] * (1 + 0.3j * np.cos(ms))[None, :]).astype(complex)
    else:
        rng = np.random.default_rng(1); y = (rng.standard_normal((nb, MM + 1)) + 0j) * np.exp(-ms / 6.0)[None, :] * 1e-2
    nst = int(os.environ.get('NSTEP', 150)); t = 0.0; t1 = time.time()
    if os.environ.get('EXPORTB'): export_bdry(os.environ['EXPORTB'])
    if os.environ.get('EXPORT'): export(os.environ['EXPORT'], y, nst); sys.exit()
    if os.environ.get('FORCE'): export_force(os.environ['FORCE'])
    if os.environ.get('ZERO0'): y = y * 0
    if os.environ.get('EXPORT2'): export2(os.environ['EXPORT2'], y, nst); sys.exit()
    if os.environ.get('IMPORTW'):
        raw = np.fromfile(os.environ['IMPORTW']); _pf = os.environ.get('IMPORTPERM'); W = [(raw[(2 * j) * nb * (MM + 1):(2 * j + 1) * nb * (MM + 1)] + 1j * raw[(2 * j + 1) * nb * (MM + 1):(2 * j + 2) * nb * (MM + 1)]).reshape(nb, MM + 1) for j in range(M)]
        if _pf: _p = np.load(_pf); W = [w[np.argsort(_p)] for w in W]
        t = (nst - 1) * H
        if os.environ.get('WEIGHT'):   # 520: weighted L2 / H1 of the final state
            Pp, om, _ = fields(W[-1]); ur = to_phys(1j * ms * Pp[0] * ri[:, None]); ut = -to_phys(Pp[1]); wph = to_phys(om)
            th_ = 2 * np.pi * np.arange(NTG) / NTG; X = rq[:, None] * np.cos(th_)[None, :]; dA = (wr[:, None] * 2 * np.pi / NTG)
            for eta in (0.0, 0.02, 0.05, 0.1):
                rho = np.exp(-eta * np.clip(X, 0, None)); L2 = np.sqrt(((ur ** 2 + ut ** 2) * rho ** 2 * dA).sum()); H1 = np.sqrt((wph ** 2 * rho ** 2 * dA).sum())
                sel = rq[:, None] * np.ones_like(X) > 36; L2o = np.sqrt((((ur ** 2 + ut ** 2) * rho ** 2 * dA)[sel]).sum())
                print('  eta %.2f: |rho v|_L2 %.3e  |rho omega|_L2 (H1 seminorm) %.3e   [r>36 share of L2: %.2f]' % (eta, L2, H1, L2o / L2), flush=True)
            e2 = (ur ** 2 + ut ** 2) * dA; tot = e2.sum()
            Em = ((np.abs(1j * ms * Pp[0] * ri[:, None]) ** 2 + np.abs(Pp[1]) ** 2) * wr[:, None]).sum(0); Em[1:] *= 2; Em /= Em.sum()
            print('   m-spectrum of |u|^2: top', ' '.join('m%d:%.2f' % (m, Em[m]) for m in np.argsort(-Em)[:6]), flush=True)
            Er = ((ur ** 2 + ut ** 2) * dA).sum(1)
            for rlo, rhi in ((1, 3), (3, 8), (8, 20), (20, 40), (40, 44), (44, 46), (46, 48.1)): sel = (rq >= rlo) & (rq < rhi); print('   r %g-%g: %.3f' % (rlo, rhi, Er[sel].sum() / tot), flush=True)
            for nm, msk in (('wake |th|<20', np.abs(np.angle(np.exp(1j * th_))) < 0.35), ('lateral 20-120', (np.abs(np.angle(np.exp(1j * th_))) >= 0.35) & (np.abs(np.angle(np.exp(1j * th_))) < 2.1)), ('upstream >120', np.abs(np.angle(np.exp(1j * th_))) >= 2.1)):
                for rlo, rhi in ((1, 36), (36, 56), (56, 60.1)):
                    sel = (rq >= rlo) & (rq < rhi); print('   %s r %g-%g: L2^2 share %.3f' % (nm, rlo, rhi, e2[np.ix_(sel, msk)].sum() / tot), flush=True)
            sys.exit()
        if os.environ.get('DUMPF'):   # 519: final state psi on a fixed (r, m) grid for cross-domain comparison
            rr = np.linspace(1.0, float(os.environ.get('RCMP', 7.0)), 400); Be = np.asarray(B.eval(rr, 0)); Be = Be if Be.shape[0] == len(rr) else Be.T
            np.savez(os.environ['DUMPF'], r=rr, psi=Be[:, keep] @ W[-1]); print('dumped', os.environ['DUMPF'], flush=True); sys.exit()
    else:
        for n in range(nst - 1): y = step(y, t)[-1]; t += H
        print('%d steps in %.0fs' % (nst - 1, time.time() - t1), flush=True)
        if os.environ.get('SAVEW'): np.concatenate([np.r_[w.real.ravel(), w.imag.ravel()] for w in step(y, t)]).tofile(os.environ['SAVEW'])
        W = step(y, t)
    sg, sw = L.leggauss(4); sg = (sg + 1) / 2; sw = sw / 2; D = F = 0.0
    for s, w_ in zip(sg, sw):
        ys, yd = poly(W, s); d, f = strong_defect(ys, yd, t + s * H); D += w_ * n2(d); F += w_ * n2(f)
        rw = np.stack([MAS[m] @ yd[:, m] + nu * AA[m] @ ys[:, m] for m in ms], 1) + proj(Nmodes(ys, t + s * H)); rf_ = np.stack([MAS[m] @ yd[:, m] for m in ms], 1)
        P_, om_, omr_ = fields(ys); B4c = np.asarray(B.eval(rq, 4)); print('  discrete weak resid %.2e ; |B4| %.2e |B3| %.2e ; <-Lap psi_t,phi> vs Mass psi_t %.2e' % (np.linalg.norm(rw) / np.linalg.norm(rf_), np.abs(B4c).max(), np.abs(Bd[3]).max(), np.linalg.norm(proj(f) - rf_) / np.linalg.norm(rf_)), flush=True)
        f2 = np.ones(MM + 1) * 2; f2[0] = 1; CP = {5: .19573, 6: .07703, 7: .03932, 8: .02306, 9: .01486, 10: .01029}[int(os.environ.get('PG', 10))]
        ev = lambda A: np.sqrt(sum((C_w * np.sqrt(((np.abs(A[i0:i0 + QG]) ** 2 * f2).sum(1) * 2 * np.pi * wr[i0:i0 + QG]).sum())) ** 2 for i0, C_w in zip(range(0, len(rq), QG), Cw)))
        Cw = [CP * ((b - a) / 2) ** 2 * np.sqrt(b / a) for a, b in els]
        cc = [(C_w * np.sqrt(((np.abs(d[i0:i0 + QG]) ** 2 * f2).sum(1) * 2 * np.pi * wr[i0:i0 + QG]).sum()), a, b) for i0, C_w, (a, b) in zip(range(0, len(rq), QG), Cw, els)]
        print('   top cells:', ' '.join('[%.3f,%.3f]:%.1e' % (a, b, v) for v, a, b in sorted(cc, reverse=True)[:5]), flush=True)
        if os.environ.get('THDIST'):
            sel = rq > RO - 0.03; dph = to_phys(d[sel]); th_ = 2 * np.pi * np.arange(NTG) / NTG; A = np.sqrt((dph ** 2 * wr[sel][:, None]).sum(0))
            for a_ in (0, 30, 60, 80, 90, 100, 120, 150, 180, 270): j = int(round(a_ / 360 * NTG)) % NTG; print('     theta %3d deg: |d| %.2e' % (a_, A[j]), flush=True)
            fph = to_phys(f[sel]); Af = np.sqrt((fph ** 2 * wr[sel][:, None]).sum(0)); print('     argmax |d| at %.1f deg; |omega_t| there %.2e, max %.2e' % (th_[A.argmax()] * 180 / np.pi, Af[A.argmax()], Af.max()), flush=True)
        pst = Bd[0] @ yd; npt = np.sqrt(((np.abs(pst) ** 2 * f2).sum(1) * 2 * np.pi * wr).sum())
        print('  V-prime (C(p) h^2) defect %.2e ; ||omega_t||_V-prime = ||psi_t||_L2 %.2e ; RATIO %.2e' % (ev(d), npt, ev(d) / npt), flush=True)
        wk = proj(d); wf = proj(f); print('  s=%.2f weak |<d,phi>|/|<f,phi>| %.2e' % (s, np.linalg.norm(wk) / np.linalg.norm(wf)), flush=True)
        for lo, hi in ((1, 1.45), (1.45, 3), (3, 8), (8, 13.8), (13.8, 14.1)):
            sel = (rq >= lo) & (rq < hi); f2 = np.ones(MM + 1) * 2; f2[0] = 1
            print('     r %.2f-%.1f strong |d| %.2e  |f| %.2e' % (lo, hi, np.sqrt(((np.abs(d[sel]) ** 2 * f2).sum(1) * wr[sel]).sum()), np.sqrt(((np.abs(f[sel]) ** 2 * f2).sum(1) * wr[sel]).sum())), flush=True)
    print('RO %g MM %d: STRONG relative L2(step) defect %.3e  (|omega_t| %.3e)' % (RO, MM, np.sqrt(D / F), np.sqrt(F)), flush=True)
