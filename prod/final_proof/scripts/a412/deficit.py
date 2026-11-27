import os,sys,numpy as np
here='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'; sys.path.insert(0,here)
os.environ.update(GAL_R='48',ORB='/tmp/R48M176/orbit.npz',SIZE='6,10,176,10,G8:2:24:3,Z8.0:96',GAL_BC_G='/tmp/g48_M176.npz')
g={'__file__':os.path.join(here,'w_s1.py')}; exec(open(os.path.join(here,'w_s1.py')).read().split('F = sample_chunked')[0],g)
core,c_,mv,KG=g['core'],g['c'],g['mv'],g['K']
rq=np.array([1.5,3,5,8,12,20,30,40,47.]); ps=[np.tensordot(c_,core.basis.eval(rq,d),axes=([2],[1])) for d in range(4)]
ur,ut,z,z1=core._derive(ps,rq); br,bt,bz,bz1=core.base_fields(rq); ur[KG]+=br[KG]; ut[KG]+=bt[KG]
Om=float(np.load('/tmp/R48M176/orbit.npz')['x'][-1]); NT=1024; th=2*np.pi*np.arange(NT)/NT; kk=np.arange(-KG,KG+1)
E=np.exp(1j*np.outer(mv,th))  # (m,theta)
dmax=np.zeros(len(rq)); gmax=np.zeros(len(rq))
for t in np.linspace(0,2*np.pi/Om,8,endpoint=False):
  ph=np.exp(1j*kk*Om*t)[:,None,None]
  UR=np.real(np.einsum('mq,mt->qt',(ur*ph).sum(0),E)); UT=np.real(np.einsum('mq,mt->qt',(ut*ph).sum(0),E))
  ux=UR*np.cos(th)-UT*np.sin(th); uy=UR*np.sin(th)+UT*np.cos(th)
  d=np.sqrt((ux-1)**2+uy**2); dmax=np.maximum(dmax,d.max(1))
for r,dm in zip(rq,dmax): print('r=%5.1f  max|U-Uinf| %.3f   kappa_c=d/nu %.1f   M_needed(polar)=%d'%(r,dm,dm/0.04,int(r/0.04)))
