"""THE COLLAR MEASUREMENT (radially SORTED -- grid.r is element-local Chebyshev, NOT monotone)."""
import numpy as np, sys
from grid import Grid
def load(fn):
    z=np.load(fn); M=int(z['M']); g=Grid(Rn=float(z['Rn']),E=int(z['E']),J=int(z['J']),
                                         Nphi=4*M+2,a=float(z['a']))
    def phys(C):
        F=np.zeros((C.shape[0],g.Nphi),dtype=complex)
        for j,m in enumerate(range(-M,M+1)): F[:,m%g.Nphi]=C[:,j]
        return np.real(np.fft.ifft(F,axis=1)*g.Nphi)
    ps=phys(z['psi']); th=g.theta[None,:]; r=g.r[:,None]
    u1=(g.dtheta(ps)/r)*np.cos(th) - (-g.dxi(ps)/r)*np.sin(th)
    o=np.argsort(g.r)
    return g.r[o], u1[o], float(z['Re'])
print("z0 = lam(1/2 - u1); the W conjugation is coercive where u1 > 1/2.")
for fn in sys.argv[1:]:
    r,u1,Re=load(fn); lam=Re/4; mn=u1.min(axis=1)
    R1=None
    for i in range(len(r)):
        if np.all(mn[i:]>0.5): R1=r[i]; break
    print("\n%s  Re=%g"%(fn,Re))
    print("     r      min_th u1    max z0")
    for i in np.linspace(0,len(r)-1,16).astype(int):
        print("  %8.3f   %+9.5f   %+8.3f"%(r[i],mn[i],lam*(0.5-mn[i])))
    print("  global min u1 = %+.5f at r = %.3f"%(mn.min(),r[mn.argmin()]))
    print("  smallest R1 with u1>1/2 for ALL r>=R1: %s"%("%.4f (= %.1f%% of R_n)"%(R1,100*R1/r[-1]) if R1 else "NONE"))
