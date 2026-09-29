"""STAGE C: the time-periodic orbit. Newton on (psi_k, om_k)_{k=0..K} and Omega, seeded from the Hopf eigenvector.
Linear solves: GMRES preconditioned by the block-diagonal per-harmonic D0(k)^{-1} (the L2'' preconditioner without
deflation first; add deflation if GMRES stalls). The K+1 factorisations are INDEPENDENT -> one process each.
Usage: python3 run_orbit.py steadyP_*.npz hopf_*.npz K amp [nproc]
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time
from lusrv import LUFarm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid; from residual import resid, jvp; from d0full2 import assemble_D0
from grid import WA
from equil import ruiz; from symmetry import embed, project, sym_project
import oseen_rows

st = np.load(sys.argv[1]); hf = np.load(sys.argv[2])
K   = int(sys.argv[3]) if len(sys.argv)>3 else 6
amp = float(sys.argv[4]) if len(sys.argv)>4 else 0.05
NP  = int(sys.argv[5]) if len(sys.argv)>5 else min(K+1, os.cpu_count())
Rn=float(st['Rn']); E=int(st['E']); Jd=int(st['J']); M=int(st['M']); Re=float(st['Re']); nu=2.0/Re
# CONTINUATION: the orbit's k=0 harmonic is an UNKNOWN, so stepping in Re needs only the target Re --
# not a steady state recomputed at that Re. RETARGET overrides it and the seed carries the state.
if os.environ.get('RETARGET'):
    Re = float(os.environ['RETARGET']); nu = 2.0/Re
    print('  RETARGET: solving at Re=%g (seed/base file is Re=%g)' % (Re, float(st['Re'])), flush=True)
# refuse a base state whose Newton did not converge (see the gate in run_steady2)
if 'resid' in st.files and float(st['resid']) > float(os.environ.get('FTOL','1e-8')):
    raise SystemExit('base state NOT converged: |F| = %.3e -- refusing to run run_orbit on it'
                     % float(st['resid']))
if 'a' in st.files and abs(float(st['a'])-WA) > 1e-12:
    raise SystemExit('wake-map mismatch: file was built with a=%g, this run has WMAP=%g'
                     % (float(st['a']), WA))

g = Grid(Rn=Rn, E=E, J=Jd, Nphi=4*M+2, a=WA); nm=2*M+1; NR=g.NR; n=NR*nm
# PORT (Sept 23): the Oseen outer rows + (W.3) replace glue.outer_psi_coeffs, which is the FREE-STREAM
# Dirichlet condition -- a different problem from the one Stage A and Stage B now solve. The drag D becomes
# an UNKNOWN (LEDGER (1.2)): A^dagger is DOUBLY bordered, drag + Omega/phase. The phase border already
# existed here (the tref row); the drag border did not.
OD = None
OS = oseen_rows.build(g, M, nu)
oidx = OS['outer']
print('  outer rows: OMDTN on, W3=%s ; drag is now an unknown (doubly bordered)' % OS['W3'], flush=True)
Om = float(hf['Omega'])
vec = hf['vec']                                    # full-length [psi; om] of the leading eigenvector
v_ps = vec[:n].reshape(NR, nm); v_om = vec[n:].reshape(NR, nm)
sc = amp*np.abs(st['om']).max()/max(1e-30, np.abs(v_om).max())
PSI = [sym_project(st['psi'], 0)] + [sym_project(sc*v_ps, 1)] + [np.zeros((NR,nm),complex) for _ in range(K-1)]
OM  = [sym_project(st['om'],  0)] + [sym_project(sc*v_om, 1)] + [np.zeros((NR,nm),complex) for _ in range(K-1)]
# --- Hopf normal-form seed: add the O(eps^2) mean-flow correction u20 and second harmonic u22 that the
# plain seed sets to ZERO. MEASURED: the missing u20 is 173x larger than the k=1 term the seed does keep.
if int(os.environ.get('NFSEED', '1')) and K >= 2:
    import nf_seed
    _p20, _o20, _p22, _o22, _d20 = nf_seed.second_order(g, M, st['psi'], st['om'],
                                                        PSI[1], OM[1], Om, nu, OS, W=M)
    PSI[0] = PSI[0] + sym_project(_p20, 0); OM[0] = OM[0] + sym_project(_o20, 0)
    PSI[2] = PSI[2] + sym_project(_p22, 2); OM[2] = OM[2] + sym_project(_o22, 2)
    _Dnf = float(np.real(_d20))     # the mean-flow correction SHIFTS the drag; dropping it left the drag
                                    # row residual at 5.1e-1 instead of 4e-15
    print('  NF seed: |u20_om|=%.3e |u22_om|=%.3e  vs |eps*v_om|=%.3e  (eps_max=%.2e)'
          % (np.abs(_o20).max(), np.abs(_o22).max(), np.abs(OM[1]).max(), nf_seed.validity()), flush=True)

for k in range(2, K+1):
    PSI[k] = sym_project(PSI[k], k); OM[k] = sym_project(OM[k], k)
EMB = {}; PRJ = {}
for k in range(K+1):
    S_,nr_ = embed(k,M,NR); P_,_ = project(k,M,NR)
    EMB[k] = sp.block_diag([S_,S_]).tocsr(); PRJ[k] = sp.block_diag([P_,P_]).tocsr()
sizes = [EMB[k].shape[1] for k in range(K+1)]; off = np.cumsum([0]+sizes); NTOT = off[-1]+2  # +Omega +D
def pack(PSI,OM,Om,D=0.0):
    v = np.zeros(NTOT, complex)
    for k in range(K+1):
        v[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([PSI[k].ravel(), OM[k].ravel()])
    v[-2] = Om; v[-1] = D; return v
def unpack(v):
    P_=[];O_=[]
    for k in range(K+1):
        full = EMB[k] @ v[off[k]:off[k+1]]
        P_.append(full[:n].reshape(NR,nm)); O_.append(full[n:].reshape(NR,nm))
    return P_,O_,v[-2].real,v[-1].real
_SEED = os.environ.get('ORBSEED', '')
if _SEED:
    _z = np.load(_SEED)
    if int(_z['M']) != M or int(_z['K']) != K or int(_z['E']) != E or int(_z['J']) != Jd:
        raise SystemExit('seed grid mismatch: seed has M=%d K=%d E=%d J=%d, this run M=%d K=%d E=%d J=%d'
                         % (int(_z['M']), int(_z['K']), int(_z['E']), int(_z['J']), M, K, E, Jd))
    if 'resid' in _z.files and float(_z['resid']) > float(os.environ.get('FTOL', '1e-8')):
        raise SystemExit('seed orbit NOT converged (|F|=%.3e) -- refusing to continue from it'
                         % float(_z['resid']))
    _zOm = float(_z['Omega']) if 'Omega' in _z.files else float(np.real(_z['x'][-2]))
    print('  seeding from %s (Re=%g, Omega=%.6f)' % (_SEED, float(_z['Re']), _zOm), flush=True)

xref = (_z['x'] if _SEED else None) if False else pack(PSI,OM,Om,(float(st['drag']) if 'drag' in st.files else 0.0) + globals().get('_Dnf',0.0))
def tangent(PSI,OM):
    t = np.zeros(NTOT, complex)
    for k in range(K+1):
        t[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([(1j*k*PSI[k]).ravel(), (1j*k*OM[k]).ravel()])
    return t
if _SEED:
    xref = _z['x'].copy()          # continuation: start from the previous orbit on the branch
tref = np.conj(tangent(PSI,OM))[:-2]; tn = np.linalg.norm(tref); tref = tref/max(tn,1e-30)
_OSC = {}
def OS_(nu_):
    """The Oseen outer rows depend on nu (the DtN symbol carries lambda = 1/nu). Under ARC continuation Re
    is an UNKNOWN, so they must be rebuilt whenever nu moves -- reusing the Re-fixed OS silently makes
    dF/dRe wrong on exactly the rows that carry the far field. Cached: one build per distinct nu."""
    if abs(nu_ - nu) < 1e-15:
        return OS
    key = round(nu_, 15)
    if key not in _OSC:
        _OSC.clear()                                   # only two nu values are ever live (x and x+h)
        _OSC[key] = oseen_rows.build(g, M, nu_)
    return _OSC[key]

def F(v, nuu=None):
    nu_ = nu if nuu is None else nuu
    P_,O_,Om_,D_ = unpack(v)
    R = resid(g,M,P_,O_,Om_,K,nu_,None,OD)
    out = np.zeros(NTOT, complex)
    for k in range(K+1):
        Rp = R[k][0].copy(); Ro = R[k][1].copy()
        Rp[oidx], Ro[oidx] = oseen_rows.apply_outer_k(g, M, P_[k], O_[k], OS_(nu_), D_, k)
        out[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([Rp.ravel(), Ro.ravel()])
    out[-2] = np.dot(tref, v[:-2]-xref[:-2])                       # phase condition  <-> Omega
    out[-1] = oseen_rows.drag_row(g, M, O_[0], OS_(nu_), D_, nu_)  # drag closure     <-> D  (k=0 only)
    return out
def JV(v, dv):
    P_,O_,Om_,D_ = unpack(v); dP,dO,dOm,dD = unpack(dv)
    R = jvp(g,M,P_,O_,Om_,dP,dO,dOm,K,nu)
    out = np.zeros(NTOT, complex)
    for k in range(K+1):
        Rp = R[k][0].copy(); Ro = R[k][1].copy()
        Rp[oidx], Ro[oidx] = oseen_rows.apply_outer_k_lin(g, M, dP[k], dO[k], OS, dD, k)
        out[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([Rp.ravel(), Ro.ravel()])
    out[-2] = np.dot(tref, dv[:-2])
    from dragwall import d_wall
    out[-1] = dD - nu*d_wall(g, M, dO[0])                          # drag row is linear in om
    return out
farm = LUFarm(range(K+1), (Rn,E,Jd,M,WA), nu, min(16,M)) if int(os.environ.get('FARM','0')) else None
print(f'grid R_n={Rn} E={E} J={Jd} M={M} Re={Re} | K={K} Omega0={Om:.6f} amp={amp} | unknowns {NTOT} | {NP} procs', flush=True)
import coupled
from dragwall import d_wall_covector

def build_J(x, nuu=None):
    nu_ = nu if nuu is None else nuu
    P_, O_, Om_, D_ = unpack(x)
    return coupled.bordered(g, M, P_, O_, Om_, K, nu_, OS_(nu_), EMB, PRJ, sizes, off, tref,
                            W=int(os.environ.get('WBAND', '0')) or M)


if os.environ.get('ILUCHECK'):
    # A FULL LU of the coupled operator will not scale: here it is 10738^2 with LU nnz 4.8e7 and it grew
    # to 6.6e7 as the harmonics developed. Production (K=8, M=60, NR=120) is a real system of ~5e5, where
    # that fill is out of reach -- the LEDGER's 30-60 GB figure was for the k=0 block (2n+1 ~ 3e4), NOT
    # for the coupled operator. Test the scalable alternative: ILU on the ASSEMBLED real operator (which
    # is a far stronger preconditioner than the per-harmonic block-Jacobi that gave rho(T) = 5..47), with
    # GMRES on top.
    import time as _t
    Ac, Bc = build_J(xref); Mr = coupled.real_matrix(Ac, Bc, NTOT); NRL = 2*NTOT-2
    def c2r(z): return np.concatenate([z.real, z.imag[:NTOT-2]])
    f0 = F(xref); b = -c2r(f0)
    t0=_t.time(); lu = spla.splu(Mr); tfull=_t.time()-t0
    print('  full LU : nnz %.2e  (%.1fs)' % (lu.L.nnz+lu.U.nnz, tfull), flush=True)
    for dt in (1e-3, 1e-4, 1e-5):
        t0=_t.time()
        try: il = spla.spilu(Mr, drop_tol=dt, fill_factor=20)
        except Exception as e: print('   ILU %.0e failed: %s'%(dt,e), flush=True); continue
        tb=_t.time()-t0
        Mop = spla.LinearOperator((NRL,NRL), matvec=il.solve, dtype=float)
        cnt=[0]; t0=_t.time()
        x_,info = spla.gmres(spla.aslinearoperator(Mr), b, M=Mop, rtol=1e-10, restart=200, maxiter=20,
                             callback=lambda r_: cnt.__setitem__(0,cnt[0]+1))
        res = np.linalg.norm(Mr@x_-b)/np.linalg.norm(b)
        print('   ILU drop=%.0e : nnz %.2e (%.1fx less than full, %.1fs)  gmres info %d its %d rel res %.2e'
              % (dt, il.L.nnz+il.U.nnz, (lu.L.nnz+lu.U.nnz)/(il.L.nnz+il.U.nnz), tb, info, cnt[0], res), flush=True)
    raise SystemExit(0)

if os.environ.get('JCHECK'):
    # The assembled bordered operator must reproduce the matrix-free JV exactly -- the check whose absence
    # let adv_fast's h-range and tophys's np.real both survive. Tested on REAL vectors in the real layout,
    # which is the object actually factorised.
    Ac, Bc = build_J(xref)
    Mr = coupled.real_matrix(Ac, Bc, NTOT)
    NRL = 2*NTOT - 2
    print('  real matrix %d x %d, nnz %.3e' % (Mr.shape[0], Mr.shape[1], Mr.nnz), flush=True)
    rng = np.random.default_rng(11)
    for t in range(3):
        y = rng.standard_normal(NRL)
        dv = y[:NTOT] + 1j*np.concatenate([y[NTOT:], np.zeros(2)])
        ref = JV(xref, dv); refr = np.concatenate([ref.real, ref.imag[:NTOT-2]])
        got = Mr @ y
        print('    trial %d : |Mr y - JV|_inf = %.3e   rel = %.3e   %s'
              % (t, np.abs(got-refr).max(), np.abs(got-refr).max()/max(np.abs(refr).max(),1e-30),
                 'PASS' if np.abs(got-refr).max()/max(np.abs(refr).max(),1e-30) < 1e-10 else 'FAIL'), flush=True)
    farm.stop() if farm else None; raise SystemExit(0)

if os.environ.get('REALCHECK'):
    # If the symmetry projection makes the unknowns REAL, then F and JV are an honest REAL-linear system
    # and the whole Newton solve should run in real arithmetic -- the complex storage is just a container
    # whose imaginary part is spurious. Test: is xref real, is F(xref) real, does JV map real to real?
    rng = np.random.default_rng(5)
    print('  max |Im xref|      = %.3e   (max|Re| = %.3e)' % (np.abs(xref.imag).max(), np.abs(xref.real).max()), flush=True)
    f0 = F(xref)
    print('  max |Im F(xref)|   = %.3e   (max|Re| = %.3e)' % (np.abs(f0.imag).max(), np.abs(f0.real).max()), flush=True)
    dr = rng.standard_normal(NTOT).astype(complex)
    jr = JV(xref, dr)
    print('  max |Im JV(real)|  = %.3e   (max|Re| = %.3e)' % (np.abs(jr.imag).max(), np.abs(jr.real).max()), flush=True)
    # and on the real subspace, is it complex-... no: is it LINEAR? scaling by a real number must commute
    print('  real-homogeneity   = %.3e' % np.abs(JV(xref, 2.5*dr) - 2.5*jr).max(), flush=True)
    farm.stop() if farm else None; raise SystemExit(0)

if os.environ.get('LINCHECK'):
    # nonlin_lin rebuilds the k<0 harmonics as conj_harm(dPSI[k]). Conjugation is REAL-linear, not
    # complex-linear. If that survives the symmetry projection then JV is not a complex-linear operator,
    # GMRES (which assumes it is) has been solving a problem that does not exist, and no amount of
    # preconditioning or rtol would ever have converged. Test: JV(x, i dv) == i JV(x, dv)?
    rng = np.random.default_rng(3)
    dv = rng.standard_normal(NTOT) + 1j*rng.standard_normal(NTOT); dv /= np.linalg.norm(dv)
    a = JV(xref, 1j*dv); b = 1j*JV(xref, dv)
    print('  |JV(i dv) - i JV(dv)| = %.4e   (|JV(dv)| = %.4e)  rel %.3e'
          % (np.abs(a-b).max(), np.abs(b).max(), np.abs(a-b).max()/max(np.abs(b).max(),1e-30)), flush=True)
    dr = rng.standard_normal(NTOT).astype(complex); dr /= np.linalg.norm(dr)
    a = JV(xref, 1j*dr); b = 1j*JV(xref, dr)
    print('  real-dv variant:        %.4e   rel %.3e'
          % (np.abs(a-b).max(), np.abs(a-b).max()/max(np.abs(b).max(),1e-30)), flush=True)
    # and additivity, which real-linearity keeps
    d2 = rng.standard_normal(NTOT) + 1j*rng.standard_normal(NTOT); d2 /= np.linalg.norm(d2)
    c = JV(xref, dv+d2) - JV(xref, dv) - JV(xref, d2)
    print('  additivity |JV(u+v)-JV(u)-JV(v)| = %.3e' % np.abs(c).max(), flush=True)
    farm.stop() if farm else None; raise SystemExit(0)

if os.environ.get('DIRECTCHECK'):
    # Is the coupled Jacobian itself solvable, or is the port producing a singular operator? Build it
    # DENSELY by columns at this small size and look at its singular values. This separates 'the
    # preconditioner is bad' from 'the operator is wrong' -- the only fork that matters right now.
    import time as _t
    t0=_t.time(); Jf = np.zeros((NTOT, NTOT), complex)
    for j in range(NTOT):
        e = np.zeros(NTOT, complex); e[j] = 1.0
        Jf[:, j] = JV(xref, e)
        if j % 1000 == 0: print('    col %d/%d (%.0fs)' % (j, NTOT, _t.time()-t0), flush=True)
    sv = np.linalg.svd(Jf, compute_uv=False)
    print('  sigma_max = %.4e  sigma_min = %.4e  cond = %.3e' % (sv[0], sv[-1], sv[0]/sv[-1]), flush=True)
    print('  smallest 6:', ' '.join('%.3e'%v for v in sv[-6:]), flush=True)
    f0 = F(xref); dx = np.linalg.solve(Jf, -f0)
    for al in (1.0, 0.5, 0.25):
        print('  direct Newton step alpha=%.3g : |F| %.4e -> %.4e'
              % (al, np.abs(f0).max(), np.abs(F(xref+al*dx)).max()), flush=True)
    farm.stop() if farm else None; raise SystemExit(0)

if os.environ.get('BLOCKCHECK'):
    # Is the preconditioner's matrix the true DIAGONAL BLOCK of the Jacobian? If not, block-Jacobi is
    # preconditioning the wrong operator and rho(T) is large for a reason that has nothing to do with
    # harmonic coupling.
    P_,O_,Om_,D_ = unpack(xref); farm.factor(P_[0], O_[0], Om_)
    for k in range(K+1):
        Dr = farm.mat(k).toarray(); nb = Dr.shape[0]
        rng = np.random.default_rng(1); cols = rng.choice(sizes[k], size=24, replace=False)
        Jb = np.zeros((sizes[k], len(cols)), complex)
        for q, j in enumerate(cols):
            e = np.zeros(NTOT, complex); e[off[k]+j] = 1.0
            Jb[:, q] = JV(xref, e)[off[k]:off[k+1]]
        Db = Dr[:sizes[k], :][:, cols]
        d = np.abs(Db - Jb); mx = max(np.abs(Jb).max(), 1e-30)
        print('  k=%d  block %d  |D0blk - Jblk|_max = %.3e  (|Jblk|=%.3e)  rel %.3e'
              % (k, sizes[k], d.max(), mx, d.max()/mx), flush=True)
        # WHERE do they disagree? split the projected block into its psi half and om half, and within
        # each report how much of the discrepancy sits on rows the projection maps from OUTER nodes.
        half = sizes[k]//2
        print('     psi-half max %.3e   om-half max %.3e' % (d[:half].max(), d[half:].max()), flush=True)
        rr = np.argsort(-d.max(axis=1))[:6]
        print('     worst rows %s  (half=%d)' % (rr.tolist(), half), flush=True)
    farm.stop() if farm else None; raise SystemExit(0)

if os.environ.get('PORTCHECK'):
    # PORT CHECK: JV must be the exact linearisation of F. This is the property whose failure (adv_fast's
    # h-range) cost the most; it is checked here before any pod time is spent.
    rng = np.random.default_rng(0)
    v0 = xref.copy()
    dv = (rng.standard_normal(NTOT) + 1j*rng.standard_normal(NTOT)); dv /= np.linalg.norm(dv)
    f0 = F(v0); Jd_ = JV(v0, dv)
    print('  |F(xref)| = %.4e' % np.abs(f0).max(), flush=True)
    for eps in (1e-5, 1e-6, 1e-7):
        fd = (F(v0+eps*dv) - f0)/eps
        num = np.abs(fd - Jd_).max(); den = max(np.abs(Jd_).max(), 1e-30)
        print('    eps=%.0e   |FD - JV|_inf = %.3e   rel = %.3e' % (eps, num, num/den), flush=True)
    # and the drag border must be exactly the drag row, at k=0 only
    e = np.zeros(NTOT, complex); e[-1] = 1.0
    print('  d(F)/dD  border entry = %.6f (must be 1)' % JV(v0, e)[-1].real, flush=True)
    print('  drag row residual at seed = %.4e' % abs(f0[-1]), flush=True)
    farm.stop() if farm else None; raise SystemExit(0)

def c2rG(z): return np.concatenate([z.real, z.imag[:NTOT-2]])
def r2cG(y): return y[:NTOT] + 1j*np.concatenate([y[NTOT:], np.zeros(2)])

ARC = float(os.environ.get('ARC', '0') or 0)
if ARC:
    # ---------------------------------------------------------------------------------------------
    # PSEUDO-ARCLENGTH CONTINUATION in (orbit, Re).
    #
    # WHY IT IS NOT OPTIONAL. Stepping in Re alone parametrises the branch by the parameter, and near a
    # Hopf point the branch is amplitude ~ sqrt(|Re - Re_c|): the map Re -> orbit has INFINITE slope at
    # onset, so any Re-step predictor is wrong by O(sqrt(dRe)) no matter how small dRe is, and at a FOLD
    # (which is where a subcritical branch must be anchored -- see the Landau verdict) the branch has no
    # Re-parametrisation at all: Newton in x at fixed Re has a SINGULAR Jacobian there and cannot turn
    # the corner. Arclength makes Re an unknown and replaces the fixed-Re equation by a scalar constraint
    # normal to the tangent, which is regular AT the fold.
    #
    #   unknowns  (x, Re)              x already carries Omega and the drag D
    #   equations  F(x, Re) = 0        the NTOT rows built above (PDE + phase + drag closure)
    #              N(x, Re) = t_x . (x - x0) + t_Re (Re - Re0) - ds = 0
    #
    # solved by BORDERING the assembled real Jacobian rather than re-assembling: two back-substitutions
    # against the SAME LU (one for the residual, one for the parameter column dF/dRe) and a 1x1 solve.
    # Cost per Newton step is therefore one extra triangular solve plus two F evaluations, not a second
    # factorisation.
    #
    # dF/dRe is taken by central differences in Re. It is EXACT to round-off in the only sense that
    # matters here: the bordering column only has to be right enough for Newton to converge, and the
    # converged point satisfies F = 0 and N = 0 as evaluated, not as differenced.
    # ---------------------------------------------------------------------------------------------
    ds   = ARC
    # the branch point's OWN Re lives in the seed orbit, not in the steady base file: under continuation
    # the base file is only a grid/geometry template and its Re is stale after the first step.
    Rex  = float(_z['Re']) if (_SEED and not os.environ.get('RETARGET')) else Re
    x    = xref.copy()
    x0   = x.copy(); Re0 = Rex
    hRe  = float(os.environ.get('ARCH', '1e-4')) * max(abs(Re0), 1.0)

    def Fp(v, Re_):  return F(v, 2.0/Re_)
    def Jp(v, Re_):  return coupled.real_matrix(*build_J(v, 2.0/Re_), NTOT)
    def dFdRe(v, Re_):
        return (c2rG(Fp(v, Re_+hRe)) - c2rG(Fp(v, Re_-hRe)))/(2*hRe)

    # ---- PREDICTOR: the branch tangent at (x0, Re0), from  J t_x + (dF/dRe) t_Re = 0  with t_Re = 1,
    # then normalised.  A stored tangent in the seed file fixes the DIRECTION so the continuation does
    # not reverse into the orbit it just came from -- the classic way an arclength run walks in place.
    t_a = time.time()
    Mr0 = Jp(x0, Re0); lu0 = spla.splu(Mr0)
    cvec = dFdRe(x0, Re0)
    tx = lu0.solve(-cvec); tRe = 1.0
    nrm = np.sqrt(tx @ tx + tRe*tRe); tx /= nrm; tRe /= nrm
    prev = None
    if _SEED and 'tan_x' in _z.files:
        prev = (_z['tan_x'], float(_z['tan_Re']))
    if prev is not None:
        if (tx @ prev[0] + tRe*prev[1]) < 0: tx, tRe = -tx, -tRe
    elif tRe * float(os.environ.get('ARCDIR', '1')) < 0:
        tx, tRe = -tx, -tRe
    print('  ARC: ds=%.4g  tangent dRe/ds=%+.6f  |t_x|=%.4f  (predictor %.1fs)'
          % (ds, tRe, np.linalg.norm(tx), time.time()-t_a), flush=True)
    if abs(tRe) < 1e-8:
        print('  ARC: |dRe/ds| < 1e-8 -- this point IS a fold to within the tangent solve', flush=True)

    if os.environ.get('ARCCHECK'):
        # (1) Is it really the TANGENT? Along a genuine tangent to a solution branch F must be O(h^2);
        #     along any wrong direction it is O(h). This is the one check that catches a sign error in
        #     the parameter column, a stale OS at the perturbed nu, and a c2r/r2c layout slip at once.
        print('  ARCCHECK tangent (|F| must fall ~ h^2):', flush=True)
        # measured as the DEVIATION from the branch-point residual, not |F| itself: the tangent solves
        # J t_x + (dF/dRe) t_Re = 0, i.e. it predicts F is UNCHANGED to first order. That statement is
        # testable at a seed that is not itself converged, which |F| ~ h^2 is not -- at such a seed |F|
        # is pinned at its own O(1) value and the test reads as a flat line whatever the tangent is.
        F0 = Fp(x0, Re0); b0 = np.abs(F0).max()
        print('    branch-point residual |F(x0)| = %.4e' % b0, flush=True)
        prevd = None
        for h in (2e-2, 1e-2, 5e-3, 2.5e-3):
            xh = r2cG(c2rG(x0) + h*tx)
            dF_ = Fp(xh, Re0 + h*tRe) - F0
            d = np.abs(c2rG(dF_)).max()          # the REAL equations -- the imaginary parts of the two
                                                 # border rows are NOT equations (real_matrix drops them)
            print('      [border imag parts, not equations: %.3e]' % np.abs(dF_.imag[-2:]).max(), flush=True)
            rate = ('  halving ratio %.2f (must -> 4)' % (prevd/d)) if prevd else ''
            print('    h=%-8.1e |F(x+ht)-F(x0)| = %.4e   /h^2 = %.3e%s' % (h, d, d/h**2, rate), flush=True)
            prevd = d
        # (1b) SPLIT the first-order error: is it the STATE Jacobian or the PARAMETER column? The tangent
        # is J t_x + c t_Re = 0, so an O(h) deviation must come from one of the two, and they are tested
        # separately against their own finite differences.
        rngd = np.random.default_rng(13)
        dxr_ = rngd.standard_normal(2*NTOT-2); dxr_ /= np.linalg.norm(dxr_)
        for h in (1e-5, 1e-6):
            fd = (c2rG(Fp(r2cG(c2rG(x0)+h*dxr_), Re0)) - c2rG(F0))/h
            an = Mr0 @ dxr_
            print('    J-column  h=%.0e : |FD-J dx|_inf = %.3e  rel %.3e'
                  % (h, np.abs(fd-an).max(), np.abs(fd-an).max()/max(np.abs(an).max(),1e-30)), flush=True)
        for h in (1e-3, 1e-4):
            fd = (c2rG(Fp(x0, Re0+h)) - c2rG(Fp(x0, Re0-h)))/(2*h)
            print('    Re-column h=%.0e : |FD-c|_inf   = %.3e  rel %.3e'
                  % (h, np.abs(fd-cvec).max(), np.abs(fd-cvec).max()/max(np.abs(cvec).max(),1e-30)), flush=True)
        resid_t = Mr0 @ tx + cvec*tRe
        print('    tangent defect |J t_x + c t_Re|_inf = %.3e   (|c|=%.3e)'
              % (np.abs(resid_t).max(), np.abs(cvec).max()), flush=True)
        wrst = np.argsort(-np.abs(resid_t))[:5]
        print('    worst tangent-defect rows %s  of %d (border rows are %d,%d)'
              % (wrst.tolist(), 2*NTOT-2, NTOT-2, NTOT-1), flush=True)

        # (2) Does the bordered elimination actually solve the bordered system?
        rng = np.random.default_rng(7)
        fr = rng.standard_normal(2*NTOT-2); nr = float(rng.standard_normal())
        y1 = lu0.solve(fr); y2 = lu0.solve(cvec)
        den = tRe - tx @ y2; dRe = (nr - tx @ y1)/den; dxr = y1 - dRe*y2
        r1 = Mr0 @ dxr + cvec*dRe - fr
        r2 = tx @ dxr + tRe*dRe - nr
        print('  ARCCHECK bordered solve: |row-block| = %.3e   |constraint| = %.3e'
              % (np.abs(r1).max(), abs(r2)), flush=True)
        farm.stop() if farm else None
        raise SystemExit(0)

    x   = r2cG(c2rG(x0) + ds*tx); Rex = Re0 + ds*tRe
    trx, trRe = tx.copy(), tRe        # the constraint uses the PREDICTOR tangent, held fixed in Newton

    nF = np.inf
    for it in range(int(os.environ.get('MAXIT','40'))):
        t0 = time.time()
        f0 = Fp(x, Rex)
        Nc = trx @ (c2rG(x) - c2rG(x0)) + trRe*(Rex - Re0) - ds
        # MEASURED in the REAL layout. The last two rows of F are the phase and drag closures, whose
        # IMAGINARY parts real_matrix drops -- they are not equations, nothing solves them, and they sit
        # at O(1e-4) forever. Including them in the stopping test puts a floor under Newton that has
        # nothing to do with the orbit: it read as an O(h) tangent error in ARCCHECK until split out.
        nF = max(np.abs(c2rG(f0)).max(), abs(Nc))
        print('ARC %2d: |F|=%.4e  |N|=%.2e  Re=%.6f  Omega=%.8f  D=%.6f  (%.0fs)'
              % (it, np.abs(c2rG(f0)).max(), abs(Nc), Rex, x[-2].real, x[-1].real, time.time()-t0), flush=True)
        if nF < 1e-11: break
        ta = time.time()
        Mr = Jp(x, Rex); lu = spla.splu(Mr); cv = dFdRe(x, Rex)
        y1 = lu.solve(-c2rG(f0)); y2 = lu.solve(cv)
        den = trRe - trx @ y2
        if abs(den) < 1e-14:
            raise SystemExit('ARC: bordered system singular (den=%.3e) -- the constraint is tangent to '
                             'the branch; reduce ds or recompute the tangent' % den)
        dRe = (-Nc - trx @ y1)/den
        dxr = y1 - dRe*y2
        print('    bordered LU nnz %.2e  dRe=%+.3e  |dx|=%.3e  (%.1fs)'
              % (lu.L.nnz+lu.U.nnz, dRe, np.linalg.norm(dxr), time.time()-ta), flush=True)
        best = None
        for al in (1.0, 0.5, 0.25, 0.125, 0.0625):
            xt = r2cG(c2rG(x) + al*dxr); Rt = Rex + al*dRe
            nn = max(np.abs(c2rG(Fp(xt, Rt))).max(),
                     abs(trx @ (c2rG(xt)-c2rG(x0)) + trRe*(Rt-Re0) - ds))
            if best is None or nn < best[2]: best = (al, Rt, nn, xt)
            if nn < nF: break
        al, Rex, _, x = best
        print('    alpha %g' % al, flush=True)

    FTOL = float(os.environ.get('FTOL', '1e-8'))
    if nF > FTOL and not int(os.environ.get('FORCE_SAVE','0')):
        raise SystemExit('ARC STEP NOT CONVERGED: |F| = %.4e > %.1e (ds=%g). Halve ds and retry.'
                         % (nF, FTOL, ds))
    # the CONVERGED tangent, for the next step's direction test
    Mrf = Jp(x, Rex); luf = spla.splu(Mrf); cf = dFdRe(x, Rex)
    txf = luf.solve(-cf); tRf = 1.0
    nrmf = np.sqrt(txf @ txf + 1.0); txf /= nrmf; tRf /= nrmf
    if (txf @ trx + tRf*trRe) < 0: txf, tRf = -txf, -tRf
    _P,_O,_Om,_D = unpack(x)
    out = 'arc_%d_%d_%d_%d_K%d_Re%s.npz' % (int(Rn), E, Jd, M, K, ('%.4f'%Rex).replace('.','p'))
    np.savez(out, x=x, K=K, Rn=Rn, E=E, J=Jd, M=M, Re=Rex, a=WA, Omega=_Om, drag=_D, resid=nF,
             tan_x=txf, tan_Re=tRf, ds=ds)
    print('saved %s  |F|=%.3e  Re=%.6f  Omega=%.6f  drag=%.6f  next dRe/ds=%+.6f'
          % (out, nF, Rex, _Om, _D, tRf), flush=True)
    farm.stop() if farm else None
    raise SystemExit(0)

for it in range(int(os.environ.get('MAXIT','40'))):
    t0=time.time(); f0=F(xref if it==0 else x);
    x = xref if it==0 else x
    nF = np.abs(f0).max()
    print(f'Newton {it:2d}: |F|={nF:.4e}  Omega={x[-2].real:.8f}  D={x[-1].real:.6f}  ({time.time()-t0:.0f}s)', flush=True)
    if nF < 1e-11: break
    P_,O_,Om_,D_ = unpack(x)
    # ---- DIRECT solve of the assembled real-linear coupled Jacobian.
    # The matrix-free GMRES path is gone. It was measured to fail for a structural reason: the
    # block-diagonal per-harmonic preconditioner gives rho(I - Pinv J) = 5..47, and GMRES did not reach
    # rtol = 1e-3 in 960 iterations at any setting -- while a DIRECT solve of the same operator produces a
    # descent step immediately (sigma_min = 2.8e-4, no kernel). The sweep needs this assembly anyway.
    def c2r(z): return np.concatenate([z.real, z.imag[:NTOT-2]])
    def r2c(y): return y[:NTOT] + 1j*np.concatenate([y[NTOT:], np.zeros(2)])
    ta = time.time(); Ac, Bc = build_J(x)
    Mr = coupled.real_matrix(Ac, Bc, NTOT)
    lu = spla.splu(Mr)
    dx = r2c(lu.solve(-c2r(f0)))
    print('    assembled %dx%d nnz %.2e, LU nnz %.2e  (%.1fs)'
          % (Mr.shape[0], Mr.shape[1], Mr.nnz, lu.L.nnz+lu.U.nnz, time.time()-ta), flush=True)
    best=None
    for al in (1.0,0.5,0.25,0.125,0.0625):
        nn = np.abs(F(x+al*dx)).max()
        if best is None or nn<best[1]: best=(al,nn)
        if nn<nF: break
    al,nn = best; x = x + al*dx
    print(f'    direct solve  alpha {al}', flush=True)

# CONVERGENCE GATE, and the save moved OUT of the Newton loop. It used to save on EVERY iteration and
# regardless of |F|, so a failed Stage C wrote an 'orbit' file that was not an orbit -- the same failure
# that poisoned the Re_c ladder via run_steady2. Nothing downstream may consume a non-converged orbit.
farm.stop() if farm else None
FTOL = float(os.environ.get('FTOL', '1e-8'))
_P, _O, _Om, _D = unpack(x)
if nF > FTOL and not int(os.environ.get('FORCE_SAVE', '0')):
    raise SystemExit('STAGE C NOT CONVERGED: |F| = %.4e > FTOL = %.1e  (Re=%g K=%d)\n'
                     '  Refusing to save. Reduce the continuation step, improve the seed, or raise K.'
                     % (nF, FTOL, Re, K))
out = 'orbit_%d_%d_%d_%d_K%d_Re%d.npz' % (int(Rn), E, Jd, M, K, int(round(Re)))
np.savez(out, x=x, K=K, Rn=Rn, E=E, J=Jd, M=M, Re=Re, a=WA, Omega=_Om, drag=_D, resid=nF)
print('saved %s   |F|=%.3e  Omega=%.6f  drag=%.6f' % (out, nF, _Om, _D), flush=True)
