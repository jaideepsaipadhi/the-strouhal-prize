# 711: base-flow constants for the far-field weighted-enstrophy estimate
import os,sys,numpy as np
here='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'; sys.path.insert(0,here)
os.environ.update(GAL_R='48',ORB='/tmp/R48M176/orbit.npz',SIZE='6,10,176,10,G8:2:24:3,Z8.0:96',GAL_BC_G='/tmp/g48_M176.npz')
g={'__file__':os.path.join(here,'w_s1.py')}; exec(open(os.path.join(here,'w_s1.py')).read().split('F = sample_chunked')[0],g)
core,c_,mv,KG=g['core'],g['c'],g['mv'],g['K']
rq=np.r_[np.linspace(1.5,10,80),np.linspace(10.2,48,120)]; NT=256; th=2*np.pi*np.arange(NT)/NT
ps=[np.tensordot(c_,core.basis.eval(rq,d),axes=([2],[1])) for d in range(4)]
ur,ut,z,z1=core._derive(ps,rq); br,bt,bz,bz1=core.base_fields(rq); ur[KG]+=br[KG]; ut[KG]+=bt[KG]; z[KG]+=bz[KG]
Om=float(np.load('/tmp/R48M176/orbit.npz')['x'][-1]); T=2*np.pi/Om; kk=np.arange(-KG,KG+1); E=np.exp(1j*np.outer(mv,th))
X=rq[:,None]*np.cos(th); Y=rq[:,None]*np.sin(th)
res={}
for t in np.arange(16)*T/16:
  ph=np.exp(1j*kk*Om*t)[:,None,None]
  F=lambda a: np.real(np.einsum('mq,mt->qt',(a*ph).sum(0),E))
  UR,UT,W=F(ur),F(ut),F(z); UX=UR*np.cos(th)-UT*np.sin(th)
  Wr=np.gradient(W,rq,axis=0); Wt=np.gradient(W,th,axis=1)/rq[:,None]; G=np.hypot(Wr,Wt)
  for r0 in (3,5,8,12,20):
    m=rq>=r0
    for key,val in (('minUx',UX[m].min()),('supGradW',G[m].max()),('supW',abs(W[m]).max()),('supUrOut_atr0',UR[np.argmin(abs(rq-r0))].max()),('wakeGradL2',np.sqrt((G[m]**2*(rq[m,None])).sum()*(rq[1]-rq[0])*(2*np.pi/NT)))):
      k_=(r0,key); res[k_]=max(res.get(k_,-1e9),val) if key!='minUx' else min(res.get(k_,1e9),val)
for r0 in (3,5,8,12,20):
  print('r0=%2d  min Ux %.3f  sup|gradW| %.3e  sup|W| %.3e  max U_r at r0 %.3f'%(r0,res[(r0,'minUx')],res[(r0,'supGradW')],res[(r0,'supW')],res[(r0,'supUrOut_atr0')]))
# where along x is the wake gradient: sup over |y|<r, as function of r
