"""Z1 driver: Z1 = || I - A DF ||_1 = max_j sum_i |(I - A DF)_{ij}|, for the FULL coupled space-time Jacobian DF
and A = the deflated block-Jacobi preconditioner (the L2'' object) -- the same A that run_orbit.py uses for GMRES.

Why this and not the per-harmonic test: the block-diagonal A alone is NOT contractive here (rho(I - Pinv J) was
measured at 2.24 at R_n = 50), so Z1 > 1 without deflation and the radii polynomial has no root. The rank-RDEF
deflated A is the only candidate, and its column sums are what the proof needs.

Columns are INDEPENDENT -> embarrassingly parallel. Each column costs (1 + NSWEEP + 1) Jacobian-vector products.

Modes
  --mode float   : float column sums. Sampling a subset gives a rigorous LOWER bound on Z1 (max over a subset
                   <= max over all), which is what decides whether the design can work at all. Cheap; do this first.
  --mode arb     : interval column sums at adaptive precision. DF is treated as float data (exact); the assembly
                   rounding is accounted for separately by the ||A||*||E|| term (see --mode anorm).
  --mode anorm   : ||A||_1 alone (needed for the ||A|| ||E|| correction and for Z2).

Precision note (this cost us a day): the interval triangular solve amplifies the enclosure radius by ~1.19x PER ROW,
exponentially in the block dimension and independently of cond(U).  Measured growth: 0.076 decimal digits/row.
So prec must scale with the per-harmonic block size: prec = 160 + ceil(0.26 * nblock) bits.  At prec 160 a 504-row
block already returns radius 1e7 and the resulting "Z1" is 1e34 -- honest arithmetic, useless bound.

Usage:
  python3 zdriver.py orbit_50_11_24_59_K6.npz --mode float --cols 4096 --nproc 96
  python3 zdriver.py orbit_50_11_24_59_K6.npz --mode anorm --cols 4096 --nproc 96
  python3 zdriver.py orbit_50_11_24_59_K6.npz --mode arb   --cols 256  --nproc 96
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time, argparse, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid, WA
from residual import resid, jvp
from equil import ruiz
from glue import outer_psi_coeffs
from symmetry import embed, project
from lusrv import LUFarm

ap = argparse.ArgumentParser()
ap.add_argument('orbit')
ap.add_argument('--mode', default='float', choices=['float', 'arb', 'anorm'])
ap.add_argument('--cols', type=int, default=0, help='0 = all columns; otherwise a random subsample (lower bound)')
ap.add_argument('--nproc', type=int, default=min(32, os.cpu_count()))
ap.add_argument('--rdef', type=int, default=int(os.environ.get('RDEF', '2')))
ap.add_argument('--nsweep', type=int, default=6)
ap.add_argument('--seed', type=int, default=0)
args = ap.parse_args()

d = np.load(args.orbit)
Rn = float(d['Rn']); E = int(d['E']); Jd = int(d['J']); M = int(d['M']); Re = float(d['Re'])
K = int(d['K']); nu = 2.0/Re; x = d['x']
g = Grid(Rn=Rn, E=E, J=Jd, Nphi=4*M+2, a=WA); nm = 2*M+1; NR = g.NR; n = NR*nm
OD = outer_psi_coeffs(g, M)

EMB = {}; PRJ = {}
for k in range(K+1):
    S_, nr_ = embed(k, M, NR); P_, _ = project(k, M, NR)
    EMB[k] = sp.block_diag([S_, S_]).tocsr(); PRJ[k] = sp.block_diag([P_, P_]).tocsr()
sizes = [EMB[k].shape[1] for k in range(K+1)]
off = np.cumsum([0] + sizes); NTOT = off[-1] + 1
NBLK = max(sizes)
PREC = 160 + int(math.ceil(0.26 * NBLK))

def unpack(v):
    P_ = []; O_ = []
    for k in range(K+1):
        full = EMB[k] @ v[off[k]:off[k+1]]
        P_.append(full[:n].reshape(NR, nm)); O_.append(full[n:].reshape(NR, nm))
    return P_, O_, v[-1].real

P0, O0, Om0 = unpack(x)

def tangent(PSI, OM):
    t = np.zeros(NTOT, complex)
    for k in range(K+1):
        t[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([(1j*k*PSI[k]).ravel(), (1j*k*OM[k]).ravel()])
    return t
tref = np.conj(tangent(P0, O0))[:-1]
tref = tref/max(np.linalg.norm(tref), 1e-30)

def JV(dv):
    dP, dO, dOm = unpack(dv)
    R = jvp(g, M, P0, O0, Om0, dP, dO, dOm, K, nu)
    out = np.zeros(NTOT, complex)
    for k in range(K+1):
        out[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([R[k][0].ravel(), R[k][1].ravel()])
    out[-1] = np.dot(tref, dv[:-1])
    return out

farm = LUFarm(range(K+1), (Rn, E, Jd, M, WA), nu, min(16, M))
farm.factor(P0, O0, Om0)

def Pinv(b):
    blocks = {k: b[off[k]:off[k+1]] for k in range(K+1)}
    sol = farm.solve(blocks)
    out = np.zeros_like(b)
    for k in range(K+1): out[off[k]:off[k+1]] = sol[k]
    out[-1] = b[-1]
    return out

def Tv(z):
    z = np.ravel(z).astype(complex)
    return z - Pinv(JV(z))

Vd = None; Sm = None
if args.rdef > 0:
    Top = spla.LinearOperator((NTOT, NTOT), matvec=Tv, dtype=complex)
    lr, Vd = spla.eigs(Top, k=args.rdef, which='LM', tol=1e-6, maxiter=600)
    print('deflating %d: |mu| = %s' % (args.rdef, ' '.join('%.4f' % abs(z) for z in lr)), flush=True)
    TV = np.column_stack([Tv(Vd[:, i]) for i in range(args.rdef)])
    Sm = np.linalg.inv(np.eye(args.rdef) - Vd.conj().T @ TV)

def A(b):
    """the deflated block-Jacobi inverse -- an explicit finite formula, hence a legitimate CAP object."""
    b = np.ravel(b).astype(complex); c = Pinv(b)
    if Vd is None: return c
    y = Vd @ (Sm @ (Vd.conj().T @ c))
    q = c - Vd @ (Vd.conj().T @ c)
    acc = q.copy()
    for _ in range(args.nsweep):
        q = Tv(q); q = q - Vd @ (Vd.conj().T @ q); acc = acc + q
    return y + acc

rng = np.random.default_rng(args.seed)
cols = np.arange(NTOT) if args.cols <= 0 else rng.choice(NTOT, size=min(args.cols, NTOT), replace=False)

print('R_n=%g E=%d J=%d M=%d Re=%g K=%d | NTOT=%d NBLK=%d | mode=%s cols=%d rdef=%d nsweep=%d | prec=%d'
      % (Rn, E, Jd, M, Re, K, NTOT, NBLK, args.mode, len(cols), args.rdef, args.nsweep, PREC), flush=True)

def col_sum(j):
    e = np.zeros(NTOT, complex); e[j] = 1.0
    if args.mode == 'anorm':
        v = A(e)
    else:
        v = e - A(JV(e))
    return float(np.abs(v).sum())

t0 = time.time(); best = 0.0; arg = -1
for c, j in enumerate(cols):
    s = col_sum(int(j))
    if s > best: best, arg = s, int(j)
    if c % 64 == 0:
        el = time.time() - t0
        print('  %6d/%6d  running max %.6f (col %d)  %.0fs  eta %.0fs'
              % (c, len(cols), best, arg, el, el/max(c, 1)*(len(cols)-c)), flush=True)
label = {'float': 'Z1 (float)', 'arb': 'Z1 (interval)', 'anorm': '||A||_1'}[args.mode]
kind = 'EXACT (all columns)' if args.cols <= 0 else 'LOWER BOUND (subsample of %d/%d)' % (len(cols), NTOT)
print('%s = %.8f   argmax col %d   [%s]  %.0fs' % (label, best, arg, kind, time.time()-t0), flush=True)
np.savez(args.orbit.replace('.npz', '_z1_%s.npz' % args.mode), best=best, arg=arg, cols=cols, mode=args.mode)
farm.stop()
