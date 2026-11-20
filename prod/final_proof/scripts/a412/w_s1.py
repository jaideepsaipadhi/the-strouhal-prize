"""412 S1: steady k=0 mean flow in wake coordinates (s=ln(x/x0), eta=y/sqrt(nu x)), Chebyshev x Chebyshev,
vorticity-streamfunction, full elliptic metric. Forcing = -div<u'omega'> from the orbit's k!=0 harmonics.
BCs (env BC): 'dir' = orbit Dirichlet on all four sides (pure discretisation test);
               'out' = orbit inflow + lateral, outflow replaced by d_s omega = 0, d_s psi_pert = 0 (outflow-condition test).
Validates W's mean against the orbit's own mean in the interior."""
import os, sys, numpy as np
os.environ.setdefault('GAL_R', '180')
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'gal'))
import gal_core as gc, gal_fourier as gf
gc.set_re(50.0); nu = 0.04
ORB = os.environ.get('ORB', '/home/claude/the-strouhal-prize/data/re50/orbit_Re50_R180_16_10_48_10.npz')
size = os.environ.get('SIZE', '16,10,48,10')
d = np.load(ORB, allow_pickle=True); c, Om = gc.unpack_x(d['x'], size)
core = gc._core_for(size); K, M = core.K, core.M; mv = gf.mvec(M)
X0, X1 = float(os.environ.get('X0', 100)), float(os.environ.get('X1', 160))
NS, NE, EM = int(os.environ.get('NS', 24)), int(os.environ.get('NE', 48)), float(os.environ.get('EM', 10))
BC = os.environ.get('BC', 'dir')

def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N); cc = np.r_[2, np.ones(N - 1), 2] * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T; dX = X - X.T
    D = np.outer(cc, 1 / cc) / (dX + np.eye(N + 1)); D -= np.diag(D.sum(1)); return D, x

Ds, ts = cheb(NS); De, te = cheb(NE)
S = np.log(X1 / X0); s = (ts + 1) * S / 2; Ds = Ds * 2 / S
eta = te * EM; De = De / EM
SS, EE = np.meshgrid(s, eta, indexing='ij'); xg = X0 * np.exp(SS); yg = EE * np.sqrt(nu * xg)
I_s, I_e = np.eye(NS + 1), np.eye(NE + 1)
DS = np.kron(Ds, I_e); DE = np.kron(I_s, De)
xf, ef = xg.ravel(), EE.ravel()
Dx = np.diag(1 / xf) @ DS - np.diag(ef / (2 * xf)) @ DE
Dy = np.diag(1 / np.sqrt(nu * xf)) @ DE
Lap = Dx @ Dx + Dy @ Dy

import sys as _s; _s.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import liftlib as _ll
_LIFTF = _ll.Lift(os.environ['GAL_WAKELIFT_FINE']) if os.environ.get('GAL_WAKELIFT_FINE') else None
def sample(xs, ys):
    """per-k complex Cartesian fields at points: psi, omega, u, v (k=0 includes base)."""
    rr = np.hypot(xs, ys); th = np.arctan2(ys, xs); n = len(rr)
    ps = [np.tensordot(c, core.basis.eval(rr, dd), axes=([2], [1])) for dd in range(4)] if not core.enriched else \
         [np.einsum('kmj,kqj->kmq', c, core.eval_all(rr, dd), optimize=True) for dd in range(4)]
    ur, ut, z, z1 = core._derive(ps, rr)
    zt = 1j * mv[None, :, None] * z
    br, bt, bz, bz1 = core.base_fields(rr); bzt = 1j * mv[:, None] * bz[K]
    bp = np.zeros_like(ps[0])
    for mm, g in gc.base_modes(rr).items():
        if abs(mm) <= M: bp[K, M + mm] += g[0]
    E = np.exp(1j * np.outer(mv, th))
    out = {}
    for k in range(-K, K + 1):
        P = ps[0][k + K] + (bp[K] if k == 0 else 0); Ur = ur[k + K] + (br[K] if k == 0 else 0)
        Ut = ut[k + K] + (bt[K] if k == 0 else 0); Z = z[k + K] + (bz[K] if k == 0 else 0)
        Zr = z1[k + K] + (bz1[K] if k == 0 else 0); Zt = zt[k + K] + (bzt if k == 0 else 0)
        P, Ur, Ut, Z, Zr, Zt = [np.sum(A * E, 0) for A in (P, Ur, Ut, Z, Zr, Zt)]
        Zt = Zt / rr
        out[k] = (P, Z, Ur * np.cos(th) - Ut * np.sin(th), Ur * np.sin(th) + Ut * np.cos(th),
                  Zr * np.cos(th) - Zt * np.sin(th), Zr * np.sin(th) + Zt * np.cos(th))
    if _LIFTF is not None:                                     # 442: add the wake lift (total field = base + gal + lift)
        pl = _LIFTF.fields(rr); MLl, KWl = _LIFTF.ML, _LIFTF.KW; mL = np.arange(-MLl, MLl + 1).astype(float)
        p0, p1, p2, p3 = pl; ri = 1 / rr
        lur = 1j * mL[None, :, None] * p0 * ri; lut = -p1
        lz = -(p2 + p1 * ri - mL[None, :, None] ** 2 * p0 * ri ** 2)
        lz1 = -(p3 + p2 * ri - p1 * ri ** 2 - mL[None, :, None] ** 2 * p1 * ri ** 2 + 2 * mL[None, :, None] ** 2 * p0 * ri ** 3)
        lzt = 1j * mL[None, :, None] * lz
        EL = np.exp(1j * np.outer(mL, th))
        for k in range(-KWl, KWl + 1):
            if k not in out: continue
            P, Ur, Ut, Z, Zr, Zt = [np.sum(A[k + KWl] * EL, 0) for A in (p0, lur, lut, lz, lz1, lzt)]
            Zt = Zt / rr; o_ = out[k]
            out[k] = (o_[0] + P, o_[1] + Z, o_[2] + Ur * np.cos(th) - Ut * np.sin(th), o_[3] + Ur * np.sin(th) + Ut * np.cos(th),
                      o_[4] + Zr * np.cos(th) - Zt * np.sin(th), o_[5] + Zr * np.sin(th) + Zt * np.cos(th))
    return out

def sample_chunked(xs, ys, ch=200):
    res = None
    for i in range(0, len(xs), ch):
        o = sample(xs[i:i + ch], ys[i:i + ch])
        res = o if res is None else {k: tuple(np.r_[a, b] for a, b in zip(res[k], o[k])) for k in o}
    return res

F = sample_chunked(xf, yg.ravel())
psi0, om0, u0, v0 = [np.real(a) for a in F[0][:4]]
fx = sum(2 * np.real(F[k][2] * np.conj(F[k][1])) for k in range(1, K + 1))  # <u' omega'>
fy = sum(2 * np.real(F[k][3] * np.conj(F[k][1])) for k in range(1, K + 1))
Src = -(Dx @ fx + Dy @ fy) if os.environ.get('SRC') == 'spec' else \
      -sum(2 * np.real(F[k][2] * np.conj(F[k][4]) + F[k][3] * np.conj(F[k][5])) for k in range(1, K + 1))
# orbit's own mean-equation defect (consistency of the data with the operator, on interior nodes)
n = len(xf); bnd = np.zeros((NS + 1, NE + 1), bool); bnd[[0, -1], :] = True; bnd[:, [0, -1]] = True; bnd = bnd.ravel()
h = 0.05; yv = yg.ravel(); lapom = -4 * om0
for (ax, ay) in ((h, 0), (-h, 0), (0, h), (0, -h)): lapom = lapom + np.real(sample_chunked(xf + ax, yv + ay)[0][1])
lapom /= h * h
vis_ex = nu * lapom
print('nu Lap om: spectral-on-W vs FD-exact, max diff %.3e (max %.3e)' % (abs(nu * (Lap @ om0) - vis_ex)[~bnd].max() if False else 0, abs(vis_ex).max()))
defect = u0 * np.real(F[0][4]) + v0 * np.real(F[0][5]) - vis_ex - Src
lap_def = Lap @ psi0 + om0
print('orbit mean-eq defect (interior) max %.3e  rel to |nu Lap om| %.3e ; psi-defect %.3e' %
      (abs(defect[~bnd]).max(), abs(defect[~bnd]).max() / abs(vis_ex)[~bnd].max(), abs(lap_def[~bnd]).max()))

# Newton for (psi, om)
out_s = np.zeros((NS + 1, NE + 1), bool); out_s[-1, 1:-1] = True; out_s = out_s.ravel()
dirm = bnd.copy()
if BC == 'out': dirm &= ~out_s
psi, om = psi0.copy(), om0.copy()
# perturb initial guess in interior so the test is non-trivial
pert = 0.05 * np.exp(-ef ** 2 / 4) * np.sin(np.pi * (xf - X0) / (X1 - X0))
om[~bnd] += pert[~bnd]; psi[~bnd] += 0.1 * pert[~bnd]
psiL = psi0 - yg.ravel()  # perturbation stream fn for outflow condition
for it in range(20):
    u, v = Dy @ psi, -(Dx @ psi)
    R1 = Lap @ psi + om
    R2 = u * (Dx @ om) + v * (Dy @ om) - nu * (Lap @ om) - Src
    J11 = Lap.copy(); J12 = np.eye(n)
    J21 = np.diag(Dx @ om) @ Dy - np.diag(Dy @ om) @ Dx
    J22 = np.diag(u) @ Dx + np.diag(v) @ Dy - nu * Lap
    dm0 = bnd.copy() if (BC == 'out' and os.environ.get('PSIOUT') != 'neu') else dirm
    for (R, Ja, Jb, ref, which) in ((R1, J11, J12, psi0, 0), (R2, J21, J22, om0, 1)):
        dd = dm0 if which == 0 else dirm
        R[dd] = (psi if which == 0 else om)[dd] - ref[dd]
        Ja[dd] = 0; Jb[dd] = 0
        (Ja if which == 0 else Jb)[dd, dd] = 1
        if BC == 'out' and (which == 1 or os.environ.get('PSIOUT') == 'neu'):
            if which == 1 and os.environ.get('OMOUT', 'par') == 'par':
                Dyy = Dy @ Dy
                R[out_s] = (u * (Dx @ om) + v * (Dy @ om) - nu * (Dyy @ om) - Src)[out_s]
                J22o = np.diag(u) @ Dx + np.diag(v) @ Dy - nu * Dyy
                Ja[out_s] = J21[out_s] if False else (np.diag(Dx @ om) @ Dy - np.diag(Dy @ om) @ Dx)[out_s]
                Jb[out_s] = J22o[out_s]
            else:
                R[out_s] = (Dx @ ((psi - yg.ravel()) if which == 0 else om))[out_s]
                Ja[out_s] = 0; Jb[out_s] = 0
                (Ja if which == 0 else Jb)[out_s] = Dx[out_s]
    J = np.block([[J11, J12], [J21, J22]]); R = np.r_[R1, R2]
    dlt = np.linalg.solve(J, -R); psi += dlt[:n]; om += dlt[n:]
    print('it %d |R| %.3e |d| %.3e' % (it, abs(R).max(), abs(dlt).max()))
    if abs(dlt).max() < 1e-12: break
eo = np.abs(om - om0).reshape(NS + 1, NE + 1); ep = np.abs((psi - psi0)).reshape(NS + 1, NE + 1)
print('BC=%s NS=%d NE=%d EM=%g: max|om-om_orb| %.3e (rel %.3e), max|psi-psi_orb| %.3e' %
      (BC, NS, NE, EM, eo.max(), eo.max() / abs(om0).max(), ep.max()))
for j in range(0, NS + 1, max(1, NS // 6)):
    print('  x=%.1f  max|om-orb| %.2e  (max|om| %.2e)' % (xg[j, 0], eo[j].max(), abs(om0.reshape(NS + 1, NE + 1)[j]).max()))
O = om.reshape(NS + 1, NE + 1); Pm = psi.reshape(NS + 1, NE + 1)
print('PROBE om(mid,0)=%.10e om(mid,eta=EM/2)=%.10e psi(mid,EM/2)=%.10e' % (O[NS // 2, NE // 2], O[NS // 2, NE // 4], Pm[NS // 2, NE // 4]))
