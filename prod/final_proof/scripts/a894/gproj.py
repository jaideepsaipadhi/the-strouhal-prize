"""how much of the closure data g (minus what the reduced trace basis can hit) lies outside the reduced angular space, by |y| on r=48"""
from common import *
import hbasis as hb
g=np.load('/tmp/cpl5b/gin.npz');K,M=int(g['K']),int(g['M']);R=Reduced(SPEC%1,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda *a:None);V=bases(R);ti=R.C.basis.trace_idx;ms=np.arange(-M,M+1);NT=2048;th=2*np.pi*np.arange(NT)/NT;ex=np.exp(1j*np.outer(ms,th));y=abs(48*np.sin(th));dn=np.cos(th)>0
C=R.C;z=np.load(OUT+'/orbit_r5b.npz');c=z['c'];K0=(c.shape[0]-1)//2;cl_=bc.closure_for(M,48.,50.) if 'bc' in globals() else None
import gal_bc as bc;Tg=bc.trace_coeffs(C.basis,c[K0-K:K0+K+1],48.);T0=bc._base_trace(48.,M);cl_=bc.closure_for(M,48.,50.);D=float(g['D']);Om=float(z['Om'])
for k in (0,1):
    A,B=cl_.rows(k,Om,Tg[K+k].T.copy()+(T0 if k==0 else 0),D)
    for nm,a,G,t in (('A',A,g['gA'][K+k],ti[0]),('B',B,g['gB'][K+k],ti[1])):
        e=a-G;W=V[k%2][t];o=e-W@(W.conj().T@e);f=abs(o@ex)**2
        print('k=%d row %s: |g| %.2e  unsatisfied %.2e (outside basis %.2e) | share by |y| 0-4,4-6,6-9,9-14,14+ downstream: '%(k,nm,np.linalg.norm(G),np.linalg.norm(e),np.linalg.norm(o)),' '.join('%.2f'%(f[dn&(y>=u)&(y<v)].sum()/f.sum()) for u,v in ((0,4),(4,6),(6,9),(9,14),(14,60))),'| by |m| 0-16,17-60,61-120,121-240',' '.join('%.0e'%np.linalg.norm(o[(abs(ms)>=u)&(abs(ms)<=v)]) for u,v in ((0,16),(17,60),(61,120),(121,240))))
