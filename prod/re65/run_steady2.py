"""STAGE A (v2): steady Navier-Stokes with the OSEEN OUTER CONDITION and the drag closure.

Differences from run_steady.py:
  - the outer rows are the exact Laplace DtN for psi and the Oseen trace for om (OUTER_CONDITION.md),
    replacing psi = R_n sin(theta), om = 0 which is wrong by the full wake deficit A = 0.29-0.44;
  - the drag D is an extra unknown closed by D = d_trace(psi), a RANK-ONE bordering with constant vectors;
  - the wake-map parameter comes from WMAP and the resolution is checked against rescheck before running.

The bordered Newton step is
        [  D0    col_D ] [dx ]   [ -F  ]
        [ row_D    1   ] [dD ] = [ -fd ]
solved by the standard two-solve bordering:  dx = -D0^{-1}F - dD * D0^{-1} col_D,
        dD = (-fd - row_D . (-D0^{-1}F)) / (1 + row_D . (-D0^{-1}col_D))  ... see below (exact, no approximation).

Usage: python3 run_steady2.py [Rn] [E] [J] [M] [Re] [schedule]
   e.g. WMAP=0.6 python3 run_steady2.py 20 8 24 50 54
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid, WA
from residual import resid, jvp
from d0full2 import assemble_D0
from equil import ruiz
from symmetry import embed, project, sym_project
import oseen_rows

Rn = float(sys.argv[1]) if len(sys.argv) > 1 else 20.0
E  = int(sys.argv[2]) if len(sys.argv) > 2 else 8
J  = int(sys.argv[3]) if len(sys.argv) > 3 else 24
M  = int(sys.argv[4]) if len(sys.argv) > 4 else 50
Ret = float(sys.argv[5]) if len(sys.argv) > 5 else 54.0

g = Grid(Rn=Rn, E=E, J=J, Nphi=4*M+2, a=WA)
nm = 2*M+1; NR = g.NR; n = NR*nm
print('grid R_n=%g E=%d J=%d M=%d a=%.3f | NR=%d nm=%d | block dim %d'
      % (Rn, E, J, M, WA, NR, nm, 2*n), flush=True)

# resolution check BEFORE anything expensive
sig = np.sqrt(2*(2.0/Ret)/Rn)
print('  wake sigma_theta = %.5f ; finest d_theta = %.5f ; points across wake = %.2f'
      % (sig, (1-WA)*2*np.pi/g.Nphi, sig/((1-WA)*2*np.pi/g.Nphi)), flush=True)

OS = oseen_rows.build(g, M, 2.0/Ret)
R_psi, R_om, col_D, row_D, c0 = oseen_rows.rows_and_borders(g, M, OS)
print('  Oseen outer rows built: |om_out| max %.3e, |s_src| max %.3e'
      % (np.abs(OS['om_out']).max(), np.abs(OS['s_src']).max()), flush=True)

S, nr_ = embed(0, M, NR); P, _ = project(0, M, NR)
S2 = sp.block_diag([S, S]).tocsr(); P2 = sp.block_diag([P, P]).tocsr()
colr = P2 @ col_D
rowr = (row_D @ S2)

N = g.Nphi; phi = 2*np.pi*np.arange(N)/N; th = phi - g.a*np.sin(phi)
coef = lambda f: (lambda C: np.array([C[m % N] for m in range(-M, M+1)]))(np.fft.fft(f)/N)
PSI = [sym_project(np.outer(g.r - 1.0/g.r, coef(np.sin(th))).astype(complex), 0)]
OM = [np.zeros((NR, nm), dtype=complex)]
Dg = 0.0

o = OS['outer']
flat = lambda R: np.concatenate([np.concatenate([a.ravel(), b.ravel()]) for a, b in R])


def F_full(PSI, OM, Dg, nu):
    R = resid(g, M, PSI, OM, 0.0, 0, nu, None, None)
    Rp, Ro = R[0]
    Rp = Rp.copy(); Ro = Ro.copy()
    Rp[o] = oseen_rows.psi_row(g, M, PSI[0], OS, Dg)
    Ro[o] = oseen_rows.om_row(g, M, OM[0], OS, Dg)
    fd = oseen_rows.drag_row(g, M, OM[0], OS, Dg, nu)
    return np.concatenate([Rp.ravel(), Ro.ravel()]), float(np.real(fd))


schedule = [2., 5., 10., 20., 30., 40., 50., Ret]
for Re in sorted(set(s for s in schedule if s <= Ret)):
    nu = 2.0/Re
    OS = oseen_rows.build(g, M, nu)
    R_psi, R_om, col_D, row_D, c0 = oseen_rows.rows_and_borders(g, M, OS)
    colr = P2 @ col_D; rowr = (row_D @ S2)
    for it in range(30):
        t0 = time.time()
        Fv, fd = F_full(PSI, OM, Dg, nu)
        nF = max(np.abs(Fv).max(), abs(fd))
        if nF < 1e-12:
            break
        Dblk = assemble_D0(g, M, PSI[0], OM[0], 0, 0.0, nu, W=min(16, M))
        Dblk = oseen_rows.patch_block(Dblk, g, M, OS)
        Dr = (P2 @ Dblk @ S2).tocsc()
        Ae, r_, c_ = ruiz(Dr)
        lu = spla.splu(Ae.tocsc())
        pre = lambda b: c_*lu.solve(r_*b)
        nred = Dr.shape[0]

        # MATRIX-FREE Jacobian. assemble_D0 is NOT the Jacobian of resid: measured 5e-4 relative
        # discrepancy even at W = M (an aliasing mismatch between adv_fast and nonlin), while jvp
        # agrees with resid to 1e-12. So D0 is used ONLY as a preconditioner, as in polish2.py.
        def JVred(vr):
            v = S2 @ np.ravel(vr).astype(complex)
            dP = [v[:n].reshape(NR, nm)]; dO = [v[n:].reshape(NR, nm)]
            R = jvp(g, M, PSI, OM, 0.0, dP, dO, 0.0, 0, nu)
            out = np.concatenate([R[0][0].ravel(), R[0][1].ravel()])
            # the outer rows are linear and exact -- overwrite with the analytic rows
            out[o*nm:(o+1)*nm] = g.dxi(dP[0])[o] + OS['lam_op'] @ dP[0][o]
            import os as _os
            if int(_os.environ.get('OMDTN', '1')):
                if OS.get('W3'):
                    # (W.3) gated row -- MUST match oseen_rows.om_row exactly. Hardcoding the ungated
                    # form here would make the matrix-free Jacobian disagree with the residual, which is
                    # precisely the adv_fast failure mode.
                    from omdtn import om_rowop
                    _A, _B = om_rowop(g, M, OS['Q'], OS['X'])
                    out[n + o*nm: n + (o+1)*nm] = _A @ g.dxi(dO[0])[o] + _B @ dO[0][o]
                else:
                    out[n + o*nm: n + (o+1)*nm] = g.dxi(dO[0])[o] - OS['Q'] @ dO[0][o]
            else:
                out[n + o*nm: n + (o+1)*nm] = dO[0][o]
            return P2 @ out

        def Bord(z):
            z = np.ravel(z).astype(complex)
            return np.concatenate([JVred(z[:-1]) + colr*z[-1], [np.dot(rowr, z[:-1]) + z[-1]]])

        def BordPre(b):
            b = np.ravel(b).astype(complex)
            u_ = pre(b[:-1]); w_ = pre(colr)
            d_ = (b[-1] - np.dot(rowr, u_))/(1.0 + np.dot(rowr, w_))
            return np.concatenate([u_ - d_*w_, [d_]])

        Aop = spla.LinearOperator((nred+1, nred+1), matvec=Bord, dtype=complex)
        Mop = spla.LinearOperator((nred+1, nred+1), matvec=BordPre, dtype=complex)
        rhs = np.concatenate([-(P2 @ Fv), [-fd]])
        sol, info = spla.gmres(Aop, rhs, M=Mop, rtol=1e-11, restart=80, maxiter=4)
        dxr = sol[:-1]; dD = sol[-1]
        dx = S2 @ dxr
        best = None
        for al in (1.0, 0.5, 0.25, 0.125, 0.0625):
            Pn = [PSI[0] + al*dx[:n].reshape(NR, nm)]
            On = [OM[0] + al*dx[n:].reshape(NR, nm)]
            Dn = Dg + al*float(np.real(dD))
            Fn, fdn = F_full(Pn, On, Dn, nu)
            v = max(np.abs(Fn).max(), abs(fdn))
            if best is None or v < best[0]: best = (v, al, Pn, On, Dn)
            if v < nF: break
        if best[0] >= nF:
            print('  Re=%5.0f it=%2d  no alpha improves |F|=%.4e -- stop' % (Re, it, nF), flush=True)
            v = nF; break
        v, al, PSI, OM, Dg = best
        print('  Re=%5.0f it=%2d |F|=%.4e  D=%.6f  alpha=%g  gmres %d  (%.1fs)'
              % (Re, it, v, Dg, al, info, time.time()-t0), flush=True)
    print('Re=%5.0f DONE |F|=%.4e  drag D=%.6f  |om|max=%.4f' % (Re, v, Dg, np.abs(OM[0]).max()), flush=True)
    # SAVE EVERY SCHEDULE STEP. The continuation already computes the steady state at Re = 2, 5, 10, 20,
    # 30, 40 on its way to the target and then discards them. Keeping them makes the whole Re-ladder free,
    # which is what the Re_c bracket needs -- no extra Stage A runs at all.
    if v <= float(os.environ.get('FTOL', '1e-8')) and int(os.environ.get('SAVE_STEPS', '1')):
        _n = 'steadyO_%d_%d_%d_%d_Re%d.npz' % (int(Rn), E, J, M, int(round(Re)))
        np.savez(_n, psi=PSI[0], om=OM[0], Rn=Rn, E=E, J=J, M=M, Re=Re, a=WA, drag=Dg, resid=v)
        print('    (saved %s)' % _n, flush=True)

# CONVERGENCE GATE. This used to save unconditionally. A failed Newton then produced a file with every
# key present and plausible numbers that was NOT a solution -- observed at Re=44/46, where |F| GREW to
# 1.1 and the state froze (identical drag and |om|max at Re=30, 40, 46). Those files then fed run_hopf
# and produced growth rates that looked like a bifurcation and were not. Record the residual, and refuse
# to write a non-solution unless explicitly forced.
FTOL = float(os.environ.get('FTOL', '1e-8'))
if v > FTOL and not int(os.environ.get('FORCE_SAVE', '0')):
    raise SystemExit('NOT CONVERGED: |F| = %.4e > FTOL = %.1e at Re = %g -- refusing to save.\n'
                     '  Nothing downstream may use a non-converged base state. Tighten the schedule,\n'
                     '  add intermediate Re steps, or set FORCE_SAVE=1 if you know what you are doing.'
                     % (v, FTOL, Ret))
np.savez('steadyO_%d_%d_%d_%d_Re%d.npz' % (int(Rn), E, J, M, int(round(Ret))),
         psi=PSI[0], om=OM[0], Rn=Rn, E=E, J=J, M=M, Re=Ret, a=WA, drag=Dg, resid=v)
ao = np.abs(OM[0]).max(axis=0)
print('\nangular spectrum of omega (the resolution check):')
for m in range(0, M+1, max(1, M//20)):
    print('  m=%3d  %.4e' % (m, max(ao[M+m], ao[M-m])))
print('saved steadyO_%d_%d_%d_%d_Re%d.npz' % (int(Rn), E, J, M, int(round(Ret))))
