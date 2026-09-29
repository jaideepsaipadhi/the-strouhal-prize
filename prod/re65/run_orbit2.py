"""STAGE C (v2): the time-periodic orbit, with a SYMMETRIC BLOCK GAUSS-SEIDEL preconditioner in the harmonic index.

Why v2 exists.  run_orbit.py preconditioned with block-diagonal D0(k)^{-1} plus rank-RDEF deflation.  Measured at
R_n=50, Re=60, K=2, amp=0.02 the deflated spectrum was |mu| = 11.2, 10.3, 3.50, 3.40, 3.38, 3.16, 3.15, 3.12 --
two isolated modes over a CONTINUUM at ~3.2.  No deflation rank clears a continuum, so the Neumann series in
run_orbit.py diverges no matter how large RDEF is.

The cause is structural, not numerical.  Block-diagonal A discards the harmonic coupling
    N_k = sum_{k'} adv(psi_{k'}, om_{k-k'}),
and near a Hopf point the k' = +-1 terms are precisely the large ones, because the first harmonic IS the solution
being continued.  Block-Jacobi throws away the dominant coupling and then asks a Neumann series to put it back.

The fix.  Block Gauss-Seidel in k uses the coupling instead of ignoring it:
    x_0 = D_0^{-1} b_0,     x_k = D_k^{-1} ( b_k - sum_{j<k} J_{kj} x_j ).
Block-tridiagonal/Thomas would be the textbook choice but is impossible here: the Schur complements
D_k - L_k M_{k-1}^{-1} U_{k-1} fill in densely and the blocks are 32450 square.  Gauss-Seidel needs no Schur
complement and no fill-in -- and the off-diagonal actions are free, because feeding the matrix-free Jacobian a
vector supported on block j alone returns J_{kj} x_j in block k for every k at once.  So a forward sweep costs
K+1 JV calls total, and the symmetric (forward + residual + backward) form costs 2K+3.  At K=2 that is 7 JV per
preconditioner application -- the same price as the 6 Neumann sweeps that were diverging.

A is still an explicit finite formula (K+1 block solves and a fixed number of Jacobian applications, in a fixed
order), so it remains a legitimate CAP object for the Z1 bound -- zdriver.py --mode anorm applies unchanged.

Deflation is kept as an OPTIONAL layer on top (RDEF, default 0).  Once GS has removed the bulk, what is left may
genuinely be a small isolated set, which is the regime deflation is for.

Usage: python3 run_orbit2.py steadyP_*.npz hopf_*.npz K amp [nproc]
Env:   RDEF=n   deflation rank applied ON TOP of GS (default 0 = pure GS)
       SGS=0/1  0 = forward sweep only, 1 = symmetric (default 1)
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lusrv import LUFarm
from grid import Grid, WA
from residual import resid, jvp
from glue import outer_psi_coeffs
from symmetry import embed, project, sym_project

st = np.load(sys.argv[1]); hf = np.load(sys.argv[2])
K   = int(sys.argv[3]) if len(sys.argv) > 3 else 2
amp = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
NP  = int(sys.argv[5]) if len(sys.argv) > 5 else min(K+1, os.cpu_count())
RDEF = int(os.environ.get('RDEF', '0'))
SGS  = int(os.environ.get('SGS', '1'))

Rn = float(st['Rn']); E = int(st['E']); Jd = int(st['J']); M = int(st['M']); Re = float(st['Re']); nu = 2.0/Re
if 'a' in st.files and abs(float(st['a'])-WA) > 1e-12:
    raise SystemExit('wake-map mismatch: file was built with a=%g, this run has WMAP=%g'
                     % (float(st['a']), WA))

g = Grid(Rn=Rn, E=E, J=Jd, Nphi=4*M+2, a=WA); nm = 2*M+1; NR = g.NR; n = NR*nm
OD = outer_psi_coeffs(g, M)
Om = float(hf['Omega'])
vec = hf['vec']
v_ps = vec[:n].reshape(NR, nm); v_om = vec[n:].reshape(NR, nm)
sc = amp*np.abs(st['om']).max()/max(1e-30, np.abs(v_om).max())
PSI = [sym_project(st['psi'], 0)] + [sym_project(sc*v_ps, 1)] + [np.zeros((NR, nm), complex) for _ in range(K-1)]
OM  = [sym_project(st['om'],  0)] + [sym_project(sc*v_om, 1)] + [np.zeros((NR, nm), complex) for _ in range(K-1)]
for k in range(2, K+1):
    PSI[k] = sym_project(PSI[k], k); OM[k] = sym_project(OM[k], k)

EMB = {}; PRJ = {}
for k in range(K+1):
    S_, nr_ = embed(k, M, NR); P_, _ = project(k, M, NR)
    EMB[k] = sp.block_diag([S_, S_]).tocsr(); PRJ[k] = sp.block_diag([P_, P_]).tocsr()
sizes = [EMB[k].shape[1] for k in range(K+1)]
off = np.cumsum([0] + sizes); NTOT = off[-1] + 1

def pack(PSI, OM, Om):
    v = np.zeros(NTOT, complex)
    for k in range(K+1):
        v[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([PSI[k].ravel(), OM[k].ravel()])
    v[-1] = Om; return v

def unpack(v):
    P_ = []; O_ = []
    for k in range(K+1):
        full = EMB[k] @ v[off[k]:off[k+1]]
        P_.append(full[:n].reshape(NR, nm)); O_.append(full[n:].reshape(NR, nm))
    return P_, O_, v[-1].real

xref = pack(PSI, OM, Om)

def tangent(PSI, OM):
    t = np.zeros(NTOT, complex)
    for k in range(K+1):
        t[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([(1j*k*PSI[k]).ravel(), (1j*k*OM[k]).ravel()])
    return t
tref = np.conj(tangent(PSI, OM))[:-1]
tref = tref/max(np.linalg.norm(tref), 1e-30)

def F(v):
    P_, O_, Om_ = unpack(v)
    R = resid(g, M, P_, O_, Om_, K, nu, None, OD)
    out = np.zeros(NTOT, complex)
    for k in range(K+1):
        out[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([R[k][0].ravel(), R[k][1].ravel()])
    out[-1] = np.dot(tref, v[:-1] - xref[:-1]); return out

def JV(v, dv):
    P_, O_, Om_ = unpack(v); dP, dO, dOm = unpack(dv)
    R = jvp(g, M, P_, O_, Om_, dP, dO, dOm, K, nu)
    out = np.zeros(NTOT, complex)
    for k in range(K+1):
        out[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([R[k][0].ravel(), R[k][1].ravel()])
    out[-1] = np.dot(tref, dv[:-1]); return out

farm = LUFarm(range(K+1), (Rn, E, Jd, M, WA), nu, min(16, M))
print('grid R_n=%g E=%d J=%d M=%d Re=%g | K=%d Omega0=%.6f amp=%g | unknowns %d | %d procs | SGS=%d RDEF=%d'
      % (Rn, E, Jd, M, Re, K, Om, amp, NTOT, NP, SGS, RDEF), flush=True)

def make_gs(x):
    """Symmetric block Gauss-Seidel in the harmonic index. Returns the preconditioner action b -> x."""
    def onto(j, xj):
        """embed block j's content in a full-length vector (zero elsewhere)"""
        w = np.zeros(NTOT, complex); w[off[j]:off[j+1]] = xj; return w

    def sweep(b, order):
        x = np.zeros(NTOT, complex)
        acc = np.zeros(NTOT, complex)          # running sum of J_{:,j} x_j over blocks j already done
        for k in order:
            rhs = b[off[k]:off[k+1]] - acc[off[k]:off[k+1]]
            xk = farm.solve_one(k, rhs)
            x[off[k]:off[k+1]] = xk
            acc += JV(x_state, onto(k, xk))    # one JV gives J_{:,k} x_k for EVERY block at once
        x[-1] = b[-1]                          # border row/col: identity
        return x

    x_state = x
    fwd = list(range(K+1)); bwd = fwd[::-1]

    def apply(b):
        b = np.ravel(b).astype(complex)
        y = sweep(b, fwd)
        if SGS:
            r = b - JV(x_state, y); r[-1] = 0.0
            y = y + sweep(r, bwd)
        return y
    return apply

x = xref
for it in range(40):
    t0 = time.time(); f0 = F(x); nF = np.abs(f0).max()
    print('Newton %2d: |F|=%.4e  Omega=%.8f  (%.0fs)' % (it, nF, x[-1].real, time.time()-t0), flush=True)
    if nF < 1e-11: break
    P_, O_, Om_ = unpack(x)
    farm.factor(P_[0], O_[0], Om_)
    GS = make_gs(x)

    def Tv(z):
        z = np.ravel(z).astype(complex); return z - GS(JV(x, z))

    # report the GS iteration spectrum -- this is the number that decides whether the design works
    Top = spla.LinearOperator((NTOT, NTOT), matvec=Tv, dtype=complex)
    try:
        lr, _ = spla.eigs(Top, k=4, which='LM', tol=1e-4, maxiter=200)
        print('    GS spectrum |mu| = ' + ' '.join('%.4f' % abs(z) for z in lr), flush=True)
    except Exception as e:
        print('    spectrum probe failed:', e, flush=True)

    Vd = None; Sm = None
    if RDEF > 0:
        try:
            lr2, Vd = spla.eigs(Top, k=RDEF, which='LM', tol=1e-6, maxiter=600)
            print('    +deflating %d: |mu| = %s' % (RDEF, ' '.join('%.4f' % abs(z) for z in lr2)), flush=True)
            TV = np.column_stack([Tv(Vd[:, i]) for i in range(RDEF)])
            Sm = np.linalg.inv(np.eye(RDEF) - Vd.conj().T @ TV)
        except Exception as e:
            print('    eigs failed, pure GS:', e, flush=True); Vd = None

    def Mv(b):
        b = np.ravel(b).astype(complex); c = GS(b)
        if Vd is None: return c
        y = Vd @ (Sm @ (Vd.conj().T @ c))
        q = c - Vd @ (Vd.conj().T @ c); acc = q.copy()
        for _ in range(4):
            q = Tv(q); q = q - Vd @ (Vd.conj().T @ q); acc = acc + q
        return y + acc

    Aop = spla.LinearOperator((NTOT, NTOT), matvec=lambda z: JV(x, np.ravel(z).astype(complex)), dtype=complex)
    Mop = spla.LinearOperator((NTOT, NTOT), matvec=Mv, dtype=complex)
    cnt = [0]
    dx, info = spla.gmres(Aop, -f0, M=Mop, rtol=1e-9, restart=60, maxiter=6,
                          callback=lambda r_: cnt.__setitem__(0, cnt[0]+1))
    dx[-1] = dx[-1].real
    best = None
    for al in (1.0, 0.5, 0.25, 0.125, 0.0625):
        nn = np.abs(F(x + al*dx)).max()
        if best is None or nn < best[1]: best = (al, nn)
        if nn < nF: break
    al, nn = best; x = x + al*dx
    print('    gmres info %d its %d  alpha %g  -> |F| %.4e' % (info, cnt[0], al, nn), flush=True)
    np.savez('orbit_%d_%d_%d_%d_K%d.npz' % (int(Rn), E, Jd, M, K), x=x, K=K, Rn=Rn, E=E, J=Jd, M=M, Re=Re, a=WA)
farm.stop()
print('saved orbit_%d_%d_%d_%d_K%d.npz  Omega=%.8f' % (int(Rn), E, Jd, M, K, x[-1].real))
