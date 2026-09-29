"""THE COLLAR MEASUREMENT. z_0 = lam(1/2 - u_1) - lam_e, so the W conjugation is coercive (z_0 < 0)
exactly where u_1 > 1/2. Question: on the REAL steady state, is there an R_1 beyond which u_1 > 1/2
everywhere in theta? The wake deficit recovers only like r^{-1/2}, so this is not obvious.
One evaluation on existing steady solutions -- no build."""
import numpy as np, sys
from grid import Grid, WA

def load(fn):
    z=np.load(fn); M=int(z['M']); g=Grid(Rn=float(z['Rn']),E=int(z['E']),J=int(z['J']),
                                         Nphi=4*M+2,a=float(z['a']))
    def phys(C):
        F=np.zeros((C.shape[0],g.Nphi),dtype=complex)
        for j,m in enumerate(range(-M,M+1)): F[:,m%g.Nphi]=C[:,j]
        return np.real(np.fft.ifft(F,axis=1)*g.Nphi)
    ps=phys(z['psi'])
    th=g.theta[None,:]; r=g.r[:,None]
    ur=g.dtheta(ps)/r
    ut=-g.dxi(ps)/r
    u1=ur*np.cos(th)-ut*np.sin(th)
    return g,r[:,0],u1,float(z['Re'])

for fn in sys.argv[1:]:
    g,r,u1,Re=load(fn)
    mn=u1.min(axis=1)                      # min over theta at each radius
    ok=np.where(mn>0.5)[0]
    # smallest R1 such that u1 > 1/2 for ALL r >= R1
    R1=None
    for i in range(len(r)):
        if np.all(mn[i:]>0.5): R1=r[i]; break
    print("\n%s   Re=%g  Rn=%g"%(fn,Re,g.Rn))
    print("   r      min_theta u1     z0max = lam(1/2-u1)   (lam=%.3f)"%(Re/4))
    for i in range(0,len(r),max(1,len(r)//14)):
        print("  %7.3f   %+10.5f        %+9.3f"%(r[i],mn[i],(Re/4)*(0.5-mn[i])))
    print("  -> global min over the whole annulus: u1 = %+.5f at r = %.3f"%(mn.min(),r[mn.argmin()]))
    print("  -> smallest R1 with u1 > 1/2 for ALL r >= R1 :  %s"%("%.4f"%R1 if R1 else "NONE -- collar fails"))
