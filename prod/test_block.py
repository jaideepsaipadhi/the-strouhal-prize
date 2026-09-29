"""Solve the scaled Poisson problem on the mapped annulus against a manufactured solution."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid; from block import poisson_block, WA
for (E,J,M) in ((6,16,12),(10,20,16),(12,20,24)):
    g = Grid(Rn=50.0, E=E, J=J, Nphi=4*M+2, a=WA)
    L, pde, G3 = poisson_block(g, M); nm = 2*M+1
    p, mth = 3, 2                                    # u = r^p cos(m theta), Lap u = (p^2-m^2) r^{p-2} cos(m theta)
    # exact coefficients in phi-Fourier at each radius
    N = g.Nphi; phi = 2*np.pi*np.arange(N)/N; th = phi - g.a*np.sin(phi)
    prof = np.cos(mth*th); c = np.fft.fft(prof)/N; cm = np.array([c[m % N] for m in range(-M, M+1)])
    U = np.outer(np.exp(p*g.xi), cm).ravel()          # exact solution coefficients
    f_rad = (p*p-mth*mth)*np.exp(p*g.xi)              # g'^3 e^{2xi} Lap u = g'^3 (p^2-m^2) r^p cos(m th)
    b = np.zeros(g.NR*nm, dtype=complex)
    for i in range(g.NR):
        if pde[i]: b[i*nm:(i+1)*nm] = f_rad[i] * (G3 @ cm)
    wall = g.J; outer = (g.E-1)*(g.J+1)
    b[wall*nm:(wall+1)*nm] = np.exp(p*g.xi[wall])*cm
    b[outer*nm:(outer+1)*nm] = np.exp(p*g.xi[outer])*cm
    u = spla.spsolve(L.tocsc(), b)
    print(f'E={E} J={J} M={M}: dim {L.shape[0]:6d}  nnz {L.nnz:8d}  rel err {np.abs(u-U).max()/np.abs(U).max():.3e}')
