"""915: puts the steady parts (harmonic 0) of two files with approximate solutions together on the finer angular mesh.  usage: merge0.py A.npz Z.npz OUTA.npz OUTZ.npz
 A: harmonics 0-2 on n intervals , Z: correction of the harmonic 0 on N = 2 n intervals, same radial knots.  OUTA = A without its splines of harmonic 0 , OUTZ = sum of the two spline functions.
 The matrix of the knot insertion is computed with fractions (Boehm), so OUTZ differs from the exact sum only by one rounding."""
import sys;from fractions import Fraction as F;import numpy as np
def insertion(n,N,p):
    """coefficients on N intervals = T (coefficients on n intervals), clamped uniform knots on [0,1], degree p"""
    t=[F(0)]*p+[F(j,n) for j in range(n+1)]+[F(1)]*p;m=n+p;T=[[F(int(i==j)) for j in range(m)] for i in range(m)]
    for x in [F(j,N) for j in range(N+1) if j*n%N]:
        k=max(i for i in range(len(t)-1) if t[i]<=x<t[i+1]);S=[]
        for i in range(m+1):
            if i<=k-p: S.append(T[i]);continue
            if i>k: S.append(T[i-1]);continue
            a=(x-t[i])/(t[i+p]-t[i]);S.append([a*u+(1-a)*v for u,v in zip(T[i],T[i-1])])
        T=S;t=t[:k+1]+[x]+t[k+1:];m+=1
    return np.array([[float(v) for v in r] for r in T])
if __name__=='__main__':
    A,Z=[dict(np.load(f)) for f in sys.argv[1:3]];n,N,p=int(A['nxi']),int(Z['nxi']),int(A['PD']);assert np.array_equal(A['rk'],Z['rk']) and list(Z['ks'])==[0] and A['ks'][0]==0 and int(Z['PD'])==p
    T=insertion(n,N,p);c=A['c'][:35,:,:,0];q=np.zeros(c.shape[:2]+(n+p,));q[:,:,1:-1]=c;v=q@T.T;assert abs(v[:,:,0]).max()==0 and abs(v[:,:,-1]).max()==0
    from scipy.interpolate import BSpline
    ts=lambda k:np.r_[[0]*p,np.arange(k+1),[k]*p]/k
    x=np.random.default_rng(1).random(200);i=np.random.default_rng(2).integers(0,c.shape[1],200)
    e=abs(np.array([BSpline(ts(n),q[0,j],p)(u)-BSpline(ts(N),v[0,j],p)(u) for j,u in zip(i,x)])).max();print('knot insertion: largest difference at 200 points %.1e of %.1e'%(e,abs(q[0]).max()))
    Z['c']=v[:,:,1:-1][:,:,:,None]+Z['c'][:35];A['c']=A['c'].copy();A['c'][:,:,:,0]=0;np.savez(sys.argv[3],**A);np.savez(sys.argv[4],**Z)
