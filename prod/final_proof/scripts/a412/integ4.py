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
def xinv(r):   # invert the blended quadratic map
    a = (RO - 1) * al / 4; b = (RO - 1) * (al / 2 + (1 - al) / 2); c = (RO - 1) * (al / 4 + (1 - al) / 2) + 1 - r
    return (-b + np.sqrt(b * b - 4 * a * c)) / (2 * a)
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
thp = 2 * np.pi * np.arange(NTP) / NTP; Rg, Tg = np.meshgrid(RQ, thp, indexing='ij'); t0 = time.time()
o = I.g['sample_chunked'](Rg.ravel() * np.cos(Tg.ravel()), Rg.ravel() * np.sin(Tg.ravel()), 400)
cc, ss = np.cos(Tg), np.sin(Tg); HT = {}
for k in range(-I.KO, I.KO + 1):
    P, Z, u, v, Zx, Zy = [np.asarray(q).reshape(Rg.shape) for q in o[k]]
    HT[k] = (u * cc + v * ss, -u * ss + v * cc, Zx * cc + Zy * ss, -Zx * ss + Zy * cc)
print('true background sampled in %.0fs' % (time.time() - t0), flush=True)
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
        ws, wd = S3.poly(Wst, s); ws = ws.copy()
        for k in range(4):   # wall-vorticity multiplier as in integ2.defect (nodal)
            d = wd - S3.rhs(ws, t + s * S3.H)
            for j, m in enumerate(ms): ws[-1, j] += Cf(m, d[1:-1, j]) / Cl[m]
        dT, f = tdefect(ws, wd, t + s * S3.H, bgT); dI, _ = tdefect(ws, wd, t + s * S3.H, bgI)
        DT += ws_ * nrm2(dT); DI += ws_ * nrm2(dI); F2 += ws_ * nrm2(f)
    print('QC %d QS %d NTP %d: relative L2(step) defect  TRUE-U %.3e   interpolated-U %.3e   (|w_t| %.3e)' % (QC, QS, NTP, np.sqrt(DT / F2), np.sqrt(DI / F2), np.sqrt(F2)), flush=True)
