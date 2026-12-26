"""908: the one test direction that fields vanishing at both ends miss: psi(wall) != psi(infinity), possible only for m=0 and odd k (net swirl).  Its equation is the angle-averaged azimuthal momentum
   r ( Om dt u_t + <u_r om> - nu om_r ) = 0  (pressure single valued), the same constant at every r when the vorticity equation holds.   usage: swirl.py ORBIT      env g6"""
import sys;sys.path.insert(0,'../a894')
from common import *
zz=np.load(sys.argv[1]);cb=zz['c'];K=(cb.shape[0]-1)//2;Om=float(zz['Om']);C=gc._core_for(SPEC%1);M=C.M;nu=.04;r=np.array([1.,1.02,1.1,1.5,2,3,5,8,12,20,30,40,44,47,48.]);m=np.arange(-M,M+1)[None,:,None];P=[np.einsum('kmj,qj->kmq',cb,np.asarray(C.basis.eval(r,d)),optimize=True) for d in range(4)]
for q,b in enumerate((r-2+1/r,1-1/r**2,2/r**3,-6/r**4)): P[q][K,M+1]+=b/2j;P[q][K,M-1]-=b/2j
ur,ut=1j*m*P[0]/r,-P[1];om=-(P[2]+P[1]/r-m**2*P[0]/r**2);omr=-(P[3]+P[2]/r-P[1]/r**2-m**2*(P[1]/r**2-2*P[0]/r**3))
for k in range(0,8):
    c=np.array([sum(ur[K+l,M+q]*om[K+k-l,M-q] for l in range(max(-K,k-K),min(K,k+K)+1) for q in range(-M,M+1)) for _ in (0,)])[0];e=r*(1j*k*Om*ut[K+k,M]+c-nu*omr[K+k,M]);print('k=%d  '%k+' '.join('%.1e'%abs(v) for v in e),'   terms at r=2: %.1e %.1e %.1e'%tuple(abs(x[4]) for x in (1j*k*Om*ut[K+k,M],c,nu*omr[K+k,M])))
