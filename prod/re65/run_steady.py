"""STAGE A: steady Navier-Stokes at production resolution, Newton with continuation in Re.
At K = 0 the Jacobian IS the D0 block, so each Newton step is one equilibrated direct solve on the symmetric subspace.
Usage:  python3 run_steady.py [Rn] [E] [J] [M] [Re_target]
Output: steadyP_<Rn>_<E>_<J>_<M>.npz   (psi, om, and the run log)
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid; from residual import resid; from d0full2 import assemble_D0, WA
from equil import ruiz; from glue import outer_psi_coeffs; from symmetry import reduce_block, embed, project, sym_project
Rn = float(sys.argv[1]) if len(sys.argv)>1 else 50.0
E  = int(sys.argv[2]) if len(sys.argv)>2 else 11
J  = int(sys.argv[3]) if len(sys.argv)>3 else 24
M  = int(sys.argv[4]) if len(sys.argv)>4 else 59
Ret= float(sys.argv[5]) if len(sys.argv)>5 else 60.0
g = Grid(Rn=Rn, E=E, J=J, Nphi=4*M+2, a=WA); nm = 2*M+1; NR = g.NR; n = NR*nm
print(f'grid: R_n={Rn} E={E} J={J} M={M}  NR={NR} nm={nm}  full block dim={2*n}', flush=True)
N = g.Nphi; phi = 2*np.pi*np.arange(N)/N; th = phi - g.a*np.sin(phi)
coef = lambda f: (lambda C: np.array([C[m % N] for m in range(-M, M+1)]))(np.fft.fft(f)/N)
OD = outer_psi_coeffs(g, M)
PSI = [sym_project(np.outer(g.r - 1.0/g.r, coef(np.sin(th))).astype(complex), 0)]
OM  = [np.zeros((NR, nm), dtype=complex)]
S, nr_ = embed(0, M, NR); P, _ = project(0, M, NR)
S2 = sp.block_diag([S, S]).tocsr(); P2 = sp.block_diag([P, P]).tocsr()
flat = lambda R: np.concatenate([np.concatenate([a.ravel(), b.ravel()]) for a, b in R])
schedule = [2., 5., 10., 20., 30., 40., 50., Ret]
for Re in schedule:
    nu = 2.0/Re
    for it in range(25):
        t0 = time.time()
        F = flat(resid(g, M, PSI, OM, 0.0, 0, nu, None, OD)); nF = np.abs(F).max()
        if nF < 1e-13: break
        D = assemble_D0(g, M, PSI[0], OM[0], 0, 0.0, nu, W=min(16, M))
        Dr = (P2 @ D @ S2).tocsc()
        Ae, r_, c_ = ruiz(Dr); lu = spla.splu(Ae.tocsc())
        # iterative refinement: the equilibrated LU leaves ~1e-9 relative, which floors Newton at ~1e-11.
        bb = -(P2 @ F); Aec = Ae.tocsc()
        y = lu.solve(r_*bb)
        for _ in range(3):
            res = r_*bb - Aec @ y
            y = y + lu.solve(res)
        dxr = c_*y
        dx = S2 @ dxr
        best = None
        for al in (1.0, 0.5, 0.25, 0.125, 0.0625):
            P2n = [PSI[0] + al*dx[:n].reshape(NR, nm)]; O2n = [OM[0] + al*dx[n:].reshape(NR, nm)]
            nn = np.abs(flat(resid(g, M, P2n, O2n, 0.0, 0, nu, None, OD))).max()
            if best is None or nn < best[1]: best = (al, nn, P2n, O2n)
            if nn < nF: break
        al, nn, PSI, OM = best
        print(f'  Re={Re:5.0f} it={it:2d} |F|={nn:.3e} alpha={al} ({time.time()-t0:.1f}s)', flush=True)
    print(f'Re={Re:5.0f} DONE |F|={nn:.3e} |om|max={np.abs(OM[0]).max():.4f}', flush=True)
np.savez(f'steadyP_{int(Rn)}_{E}_{J}_{M}.npz', psi=PSI[0], om=OM[0], Rn=Rn, E=E, J=J, M=M, Re=Ret, a=WA)
print('saved steadyP_%d_%d_%d_%d.npz' % (int(Rn), E, J, M))
