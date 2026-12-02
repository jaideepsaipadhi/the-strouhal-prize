# 699: Lemma W -- principal Floquet exponent of the scalar weight problem  d_tau w = U.grad w + nu' Lap w + 2 S_eff w  (tau = -t)
import os,sys,numpy as np,time
here='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'; sys.path.insert(0,here)
os.environ.update(GAL_R='48',ORB='/tmp/R48M176/orbit.npz',SIZE='6,10,176,10,G8:2:24:3,Z8.0:96',GAL_BC_G='/tmp/g48_M176.npz')
g={'__file__':os.path.join(here,'w_s1.py')}; exec(open(os.path.join(here,'w_s1.py')).read().split('F = sample_chunked')[0],g)
core,c_,mv,KG=g['core'],g['c'],g['mv'],g['K']
NR,NT,NS=int(os.environ.get('NR','160')),int(os.environ.get('NTH','192')),int(os.environ.get('NSNAP','48'))
x=np.linspace(0,1,NR); rq=1+47*x**2   # clustered at the wall
ps=[np.tensordot(c_,core.basis.eval(rq,d),axes=([2],[1])) for d in range(4)]
ur,ut,z,z1=core._derive(ps,rq); br,bt,bz,bz1=core.base_fields(rq); ur[KG]+=br[KG]; ut[KG]+=bt[KG]
Om=float(np.load('/tmp/R48M176/orbit.npz')['x'][-1]); T=2*np.pi/Om; th=2*np.pi*np.arange(NT)/NT; kk=np.arange(-KG,KG+1); E=np.exp(1j*np.outer(mv,th)); nu=0.04
URs=[];UTs=[];SEs=[]
for t in np.arange(NS)*T/NS:
  ph=np.exp(1j*kk*Om*t)[:,None,None]
  UR=np.real(np.einsum('mq,mt->qt',(ur*ph).sum(0),E)); UT=np.real(np.einsum('mq,mt->qt',(ut*ph).sum(0),E))
  a=np.gradient(UR,rq,axis=0); b=np.gradient(UR,th,axis=1)/rq[:,None]-UT/rq[:,None]; c=np.gradient(UT,rq,axis=0); d=np.gradient(UT,th,axis=1)/rq[:,None]+UR/rq[:,None]
  e=np.sqrt(((a-d)/2)**2+((b+c)/2)**2); al=nu/(8*(rq-1+1e-12)**2)[:,None]; SEs.append(np.clip(e-al,0,None)); URs.append(UR); UTs.append(UT)
URs,UTs,SEs=map(np.array,(URs,UTs,SEs)); print('sup S_eff %.3f'%SEs.max(),flush=True)
dr=np.diff(rq); rc=rq; dth=2*np.pi/NT
# explicit upwind for v = -U (tau runs backward: w is advected by -U), Neumann in r, periodic in theta
def rhs(w,i):
  vr=URs[i]; vt=UTs[i]   # d_tau w = U.grad w  => characteristic speed -U ; upwind accordingly
  wr_f=np.zeros_like(w); wr_b=np.zeros_like(w)
  wr_f[:-1]=(w[1:]-w[:-1])/dr[:,None]; wr_b[1:]=(w[1:]-w[:-1])/dr[:,None]
  gr=np.where(vr>0,wr_f,wr_b)       # U.grad w with w moving opposite to U: use downstream (forward) difference when U>0
  wt_f=(np.roll(w,-1,1)-w)/dth; wt_b=(w-np.roll(w,1,1))/dth
  gt=np.where(vt>0,wt_f,wt_b)/rc[:,None]
  L=np.zeros_like(w); L[1:-1]=((w[2:]-w[1:-1])/dr[1:,None]-(w[1:-1]-w[:-2])/dr[:-1,None])/(0.5*(dr[1:]+dr[:-1]))[:,None]
  L+= (np.roll(w,-1,1)-2*w+np.roll(w,1,1))/(dth*rc[:,None])**2
  return vr*gr+vt*gt+(nu/2)*L+2*SEs[i]*w
vmax=np.abs(URs).max()/dr.min()+np.abs(UTs).max()/(dth*rc[0])+2*(nu/2)*(1/dr.min()**2+1/(dth*rc[0])**2)+2*SEs.max(); dt=0.4/vmax; nst=int(np.ceil(T/dt/NS))*NS; dt=T/nst
print('dt %.2e  steps/period %d'%(dt,nst),flush=True)
for lam in map(float,os.environ.get('LAMS','0.25,0.3,0.4,0.5').split(',')):
  w=np.ones((NR,NT))/(2*lam); t0=time.time(); prev=None
  for p in range(int(os.environ.get('NP','12'))):
    WS=np.zeros((NS,NR,NT))
    for s_ in range(nst):
      i=(-s_*NS//nst)%NS; w=w+dt*(rhs(w,i)-2*lam*w+1.0)
      if s_%(nst//NS)==0: WS[i]=w.copy()
    sw=WS.max(); ch=0 if prev is None else abs(sw-prev)/sw; prev=sw
    if ch<1e-4 and p>1: break
  M=np.exp(lam*T)*np.sqrt(2*lam*sw)
  lw=np.log(WS); gr_=np.abs(np.diff(lw,axis=1))/dr[None,:,None]; gt_=np.abs(np.roll(lw,-1,2)-lw)/(dth*rc[None,:,None])
  print('   sup|d_r ln w| %.2f  sup|r^-1 d_th ln w| %.2f ; at r<3: %.2f %.2f ; r>3: %.2f %.2f'%(gr_.max(),gt_.max(),gr_[:,rq[:-1]<3].max(),gt_[:,rq<3].max(),gr_[:,rq[:-1]>=3].max(),gt_[:,rq>=3].max()))
  np.savez('/tmp/lyapw_%g.npz'%lam,w=WS,r=rq,th=th)
  print('lam %.3f: periods %d  sup w %.3e  inf w %.3e (>= %.3e)  M <= e^{lam T} sqrt(sup/inf) = %.1f   [change %.1e]'%(lam,p+1,sw,WS.min(),1/(2*lam),np.exp(lam*T)*np.sqrt(sw/WS.min()),ch),flush=True)
