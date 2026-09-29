import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid; from assemble import radial_blocks
# exact: u = r^p  (mode m=0): Lap u = p^2 r^{p-2};  u = r^p cos(m th) -> radial part r^p with Lap = (p^2-m^2) r^{p-2}
for (E,J) in ((6,16),(10,20),(15,24)):
    g = Grid(Rn=300.0, E=E, J=J, Nphi=16, a=0.0)
    for (p,m) in ((3,2),(4,1)):
        A, pde = radial_blocks(g, m)
        b = np.zeros(g.NR)
        b[pde] = (p*p - m*m) * np.exp((p-2)*g.xi[pde])
        # boundary values
        b[0*0 + (g.J)] = np.exp(p*0.0)              # inner end of element 0 = wall r=1
        b[0] = np.exp(p*g.xi[0])                    # outer end of last... (row 0 is elem0 outer) -> set below properly
        # locate wall row and outer row
        wall = g.J; outer = (g.E-1)*(g.J+1) + 0
        b[wall] = 1.0**p; b[outer] = g.Rn**p
        u = spla.spsolve(A.tocsc(), b)
        ex = np.exp(p*g.xi)
        print(f'E={E} J={J} p={p} m={m}: max rel err = {np.abs(u-ex).max()/np.abs(ex).max():.3e}')
