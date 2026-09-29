"""Manufactured-solution test: Lap(r^p cos(m theta)) = (p^2 - m^2) r^{p-2} cos(m theta)."""
import numpy as np, sys
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid
for (E,J,Nphi) in ((6,16,48),(10,20,64),(15,24,96),(15,24,144)):
    g = Grid(Rn=300.0, E=E, J=J, Nphi=Nphi)
    R, TH = g.r[:,None], g.theta[None,:]
    err=[]
    for (p,m) in ((4,2),(2,2),(3,1),(5,3)):
        f = R**p * np.cos(m*TH); exact = (p*p-m*m) * R**(p-2) * np.cos(m*TH)
        num = g.lap(f)
        sc = np.abs(exact).max()
        err.append(np.abs(num-exact).max()/sc)
    print(f'E={E:3d} J={J:3d} Nphi={Nphi:4d}  NR={g.NR:5d}  rel Lap errors: '+'  '.join(f'{e:.3e}' for e in err))
