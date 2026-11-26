"""517 stage 3 (step 1): TRUE defect of the integ3 trajectory, with the TRUE background U sampled at off-node radii (no interpolation of U).
Radial cells = union of gal element boundaries and lift nodes in [1, RO]; QC Gauss points per cell (in xi); theta on NTP-point grid (exact products if
NTP > 2*max kept m + max U m); time: QS Gauss points per step. Reports relative L2 defect, and splits off the part due to U - I_N U.
usage: integ4.py orb size liftfine   env as integ3 plus QC QS NTP"""
import os, sys, numpy as np, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import integ3 as S3
import integ1 as I
from integ2 import Cf, Cl
QC = int(os.environ.get('QC', 16)); QS = int(os.environ.get('QS', 6)); NTP = int(os.environ.get('NTP', 640))
ms, NR, nu, RO = I.ms, I.NR, I.nu, I.RO
xi_n = I.xi; al = 0.6
rmap = lambda x: 1 + (RO - 1) * (al * (1 + x) ** 2 / 4 + (1 - al) * (1 + x) / 2)
def xinv(r):   # invert the blended quadratic map: y = 1 + xi, a y^2 + b y = r - 1
    a = (RO - 1) * al / 4; b = (RO - 1) * (1 - al) / 2
    return (-b + np.sqrt(b * b + 4 * a * (r - 1))) / (2 * a) - 1
assert abs(xinv(rmap(0.3)) - 0.3) < 1e-12
# cells
els = [e for e in I.g['core'].basis.elems if e[0] < RO]; bnd = sorted(set([1.0, RO] + [e[0] for e in els if 1 < e[0] < RO] + [e[1] for e in els if 1 < e[1] < RO]))
rf = np.load(sys.argv[3])['rf']; bnd = np.array(sorted(set(bnd) | set(rf[(rf > 1) & (rf < RO)])))
xq, wq = np.polynomial.legendre.leggauss(QC); XQ = []; WQ = []
for a, b in zip(bnd[:-1], bnd[1:]):
    xa, xb = xinv(a), xinv(b); XQ.append((xa + xb) / 2 + (xb - xa) / 2 * xq); WQ.append((xb - xa) / 2 * wq)
XQ = np.concatenate(XQ); WQ = np.concatenate(WQ); RQ = rmap(XQ); RX = (RO - 1) * (al * (1 + XQ) / 2 + (1 - al) / 2)
print('cells %d, quad radii %d' % (len(bnd) - 1, len(RQ)), flush=True)
# barycentric interpolation matrix from Chebyshev nodes (xi) to XQ
c = np.r_[0.5, np.ones(NR - 1), 0.5] * (-1) ** np.arange(NR + 1); Wb = c[None, :] / (XQ[:, None] - xi_n[None, :]); Wb /= Wb.sum(1, keepdims=True)
# true background at quad radii on NTP grid
G = I.g; core, c_, mv, KG, MG, gc = G['core'], G['c'], G['mv'], G['K'], G['M'], G['gc']; t0 = time.time()
def polar_modes(rr):   # exact angular modes (k, m) of U_r, U_th, Om_r, Om_th/r at radii rr: gal + base + lift (no point sampling)
    out = {}
    for i0 in range(0, len(rr), 64):
        r_ = rr[i0:i0 + 64]
        ps = [np.tensordot(c_, core.basis.eval(r_, dd), axes=([2], [1])) for dd in range(4)]
        ur, ut, z, z1 = core._derive(ps, r_); zt = 1j * mv[None, :, None] * z / r_
        br, bt, bz, bz1 = core.base_fields(r_); ur[KG] += br[KG]; ut[KG] += bt[KG]; z1[KG] += bz1[KG]; zt[KG] += 1j * mv[:, None] * bz[KG] / r_
        blocks = {mm: (ur, ut, z1, zt, mv) for mm in [0]}
        L_ = G['_LIFTF']
        if L_ is not None:
            p0, p1, p2, p3 = L_.fields(r_); mL = np.arange(-L_.ML, L_.ML + 1).astype(float); ri = 1 / r_
            lur = 1j * mL[None, :, None] * p0 * ri; lut = -p1
            lz = -(p2 + p1 * ri - mL[None, :, None] ** 2 * p0 * ri ** 2)
            lz1 = -(p3 + p2 * ri - p1 * ri ** 2 - mL[None, :, None] ** 2 * p1 * ri ** 2 + 2 * mL[None, :, None] ** 2 * p0 * ri ** 3)
            lzt = 1j * mL[None, :, None] * lz * ri
        for k in range(-I.KO, I.KO + 1):
            A = np.zeros((4, NTP, len(r_)), complex)
            for j, F in enumerate((ur, ut, z1, zt)): A[j][np.mod(mv.astype(int), NTP)] += F[k + KG]
            if L_ is not None and abs(k) <= L_.KW:
                for j, F in enumerate((lur, lut, lz1, lzt)): A[j][np.mod(mL.astype(int), NTP)] += F[k + L_.KW]
            out.setdefault(k, []).append((np.fft.ifft(A, axis=1) * NTP).transpose(0, 2, 1).astype(np.complex64))
    return {k: np.concatenate(v, axis=1) for k, v in out.items()}
PM = polar_modes(RQ)
HT = {k: tuple(PM[k][j] for j in range(4)) for k in PM}; del PM
print('true background (spectral) in %.0fs' % (time.time() - t0), flush=True)
def bgT(t): return [sum((HT[k][j] * np.exp(1j * k * I.Om * t)).real for k in HT) for j in range(4)]
# nodal background interpolated (what the stepper effectively uses), for the split
def bgI(t):
    out = []
    for q in I.bg(t):   # (NR+1, NT) physical -> modes -> interp in r -> NTP grid
        Qm = np.fft.rfft(q, axis=1) / q.shape[1]; Qi = Wb @ Qm
        out.append(np.fft.irfft(np.pad(Qi, ((0, 0), (0, NTP // 2 + 1 - Qi.shape[1]))) * NTP, NTP, axis=1))
    return out
up = lambda a: np.fft.irfft(np.pad(a, ((0, 0), (0, NTP // 2 + 1 - a.shape[1]))) * (NTP / I.NT), NTP, axis=1)   # spectral (.., m) with integ1 scaling -> NTP grid
def tdefect(ws, wd, t, bgf):
    ps = I.psi_of(ws); W = lambda A: Wb @ A
    w_, wr_, wrr_ = W(ws), W(I.Dr @ ws), W(I.Drr @ ws); wd_ = W(wd); p_, pr_ = W(ps), W(I.Dr @ ps)
    lap = wrr_ + wr_ / RQ[:, None] - (ms ** 2)[None, :] * w_ / RQ[:, None] ** 2
    Ur, Ut, Or, Ot = bgf(t)
    dwr = up(wr_); dwt = up(1j * ms * w_) / RQ[:, None]; ur = up(1j * ms * p_) / RQ[:, None]; ut = -up(pr_)
    N = -(Ur * dwr + Ut * dwt) - (ur * Or + ut * Ot)
    if os.environ.get('DBG'):
        for lo, hi in ((1, 1.1), (1.1, 2), (2, 15)):
            sel = (RQ >= lo) & (RQ < hi); q = up(wd_ - nu * lap) - N; print('   band %.1f-%.1f |wd| %.2e |def| %.2e' % (lo, hi, np.sqrt(((up(wd_)[sel] ** 2).mean(1) * RQ[sel] * RX[sel] * WQ[sel]).sum()), np.sqrt(((q[sel] ** 2).mean(1) * RQ[sel] * RX[sel] * WQ[sel]).sum())))
    if os.environ.get('DBG'): print('  dbg |wd| %.3e |nu lap| %.3e |N| %.3e |wd - nu lap - N| %.3e' % tuple(np.sqrt(nrm2(q)) for q in (up(wd_), up(nu * lap), N, up(wd_ - nu * lap) - N)), flush=True)
    return up(wd_ - nu * lap) - N, up(wd_)
def nrm2(A): return ((A ** 2).mean(1) * 2 * np.pi * RQ * RX * WQ).sum()
if __name__ == '__main__':
    shp = (NR + 1, len(ms)); rng = np.random.default_rng(1)
    w = (rng.standard_normal(shp) * np.exp(-np.arange(shp[1]) / 6.0)[None, :] * np.exp(-((I.r - 3) / 2) ** 2)[:, None]).astype(complex); w[0] = 0; w /= abs(w).max()
    nst = int(os.environ.get('NSTEP', 150)); t = 0.0
    for n in range(nst - 1): w = S3.step(w, t)[-1]; t += S3.H
    Wst = S3.step(w, t); sg, swt = np.polynomial.legendre.leggauss(QS); sg = (sg + 1) / 2; swt = swt / 2
    DT = DI = F2 = 0.0
    for s, ws_ in zip(sg, swt):
        def adj(sv):   # trajectory at s with the wall vorticity fixed by the BC multiplier (integ2.defect)
            ws, wd = S3.poly(Wst, sv); ws = ws.copy()
            for k in range(4):
                d = wd - S3.rhs(ws, t + sv * S3.H)
                for j, m in enumerate(ms): ws[-1, j] += Cf(m, d[1:-1, j]) / Cl[m]
            return ws, wd
        ws, wd = adj(s); e_ = 1e-4; wd = wd.copy(); wd[-1] = (adj(s + e_)[0][-1] - adj(s - e_)[0][-1]) / (2 * e_ * S3.H)   # coherent wall-row derivative
        dT, f = tdefect(ws, wd, t + s * S3.H, bgT); dI, _ = tdefect(ws, wd, t + s * S3.H, bgI)
        DT += ws_ * nrm2(dT); DI += ws_ * nrm2(dI); F2 += ws_ * nrm2(f)
    print('QC %d QS %d NTP %d: relative L2(step) defect  TRUE-U %.3e   interpolated-U %.3e   (|w_t| %.3e)' % (QC, QS, NTP, np.sqrt(DT / F2), np.sqrt(DI / F2), np.sqrt(F2)), flush=True)
