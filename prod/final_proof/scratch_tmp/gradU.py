import os,sys,numpy as np
here='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'; sys.path.insert(0,here)
os.environ.update(GAL_R='48',ORB='/tmp/R48M176/orbit.npz',SIZE='6,10,176,10,G8:2:24:3,Z8.0:96',GAL_BC_G='/tmp/g48_M176.npz')
g={'__file__':os.path.join(here,'w_s1.py')}; exec(open(os.path.join(here,'w_s1.py')).read().split('F = sample_chunked')[0],g)
core,c_,mv,KG=g['core'],g['c'],g['mv'],g['K']
rq=np.concatenate([1+np.geomspace(1e-3,7,120),np.linspace(8.05,47.9,200)])
ps=[np.tensordot(c_,core.basis.eval(rq,d),axes=([2],[1])) for d in range(4)]
ur,ut,z,z1=core._derive(ps,rq); br,bt,bz,bz1=core.base_fields(rq); ur[KG]+=br[KG]; ut[KG]+=bt[KG]
Om=float(np.load('/tmp/R48M176/orbit.npz')['x'][-1]); NT=512; th=2*np.pi*np.arange(NT)/NT; kk=np.arange(-KG,KG+1); E=np.exp(1j*np.outer(mv,th))
nu=0.04; G=np.zeros((len(rq),NT)); Uf=np.zeros_like(G)
for t in np.linspace(0,2*np.pi/Om,6,endpoint=False):
  ph=np.exp(1j*kk*Om*t)[:,None,None]
  UR=np.real(np.einsum('mq,mt->qt',(ur*ph).sum(0),E)); UT=np.real(np.einsum('mq,mt->qt',(ut*ph).sum(0),E))
  dr=lambda F: np.gradient(F,rq,axis=0); dth=lambda F: np.gradient(F,th,axis=1)
  a=dr(UR); b=dth(UR)/rq[:,None]-UT/rq[:,None]; c=dr(UT); d=dth(UT)/rq[:,None]+UR/rq[:,None]
  g_=np.sqrt(a*a+b*b+c*c+d*d); G=np.maximum(G,g_); Uf=np.maximum(Uf,np.sqrt(UR**2+UT**2))
np.savez('/tmp/gradU.npz',r=rq,th=th,G=G,U=Uf)
# P_N size: local kappa_c^2 = |gradU|/(nu eps); dofs ~ int kappa^2/pi^2 dA (2 real comps)
for eps in (0.05,0.02):
  k2=G/(nu*eps); dA=np.gradient(rq)[:,None]*rq[:,None]*(2*np.pi/NT)
  msk=k2>(1/1.0)**2  # only where resolution finer than 1 needed... count all
  print('eps',eps,'spatial dofs ~ %.2e'%(2*(k2*dA).sum()/np.pi**2), ' needed max angular M(r):',[int(np.sqrt(k2[i].max())*rq[i]) for i in np.searchsorted(rq,[1.1,2,3,5,8,20,47])])
# time tail per k: eps_t = sup |gradU| |U|^2/(nu k^2 Om^2)  ; also sup gradU/(nu kappa^2)-free version
w=G*Uf**2; print('sup |gradU||U|^2 = %.3f at r=%.2f ; sup |gradU| = %.2f at r=%.3f'%(w.max(),rq[np.unravel_index(w.argmax(),w.shape)[0]],G.max(),rq[np.unravel_index(G.argmax(),G.shape)[0]]))
for K in (10,16,24,36): print('K_t=%d eps_t=%.3f'%(K,w.max()/(nu*K**2*Om**2)))
# strain-only, minus Hardy allowance nu/(8 (r-1)^2) with half viscosity kept
E2=np.zeros_like(G)
for t in np.linspace(0,2*np.pi/Om,6,endpoint=False):
  ph=np.exp(1j*kk*Om*t)[:,None,None]
  UR=np.real(np.einsum('mq,mt->qt',(ur*ph).sum(0),E)); UT=np.real(np.einsum('mq,mt->qt',(ut*ph).sum(0),E))
  a=np.gradient(UR,rq,axis=0); b=np.gradient(UR,th,axis=1)/rq[:,None]-UT/rq[:,None]; c=np.gradient(UT,rq,axis=0); d=np.gradient(UT,th,axis=1)/rq[:,None]+UR/rq[:,None]
  E2=np.maximum(E2,np.sqrt(((a-d)/2)**2+((b+c)/2)**2))
al=nu/(8*(rq-1)**2)[:,None]; Se=np.clip(E2-al,0,None); nup=nu/2
print('sup strain %.2f ; sup (e-a)+ %.2f at r=%.3f'%(E2.max(),Se.max(),rq[np.unravel_index(Se.argmax(),Se.shape)[0]]))
w2=Se*Uf**2; print('sup (e-a)+|U|^2 %.3f at r=%.3f'%(w2.max(),rq[np.unravel_index(w2.argmax(),w2.shape)[0]]))
for K in (10,16,24,36): print('K_t=%d eps_t=%.3f'%(K,w2.max()/(nup*K**2*Om**2)))
dA=np.gradient(rq)[:,None]*rq[:,None]*(2*np.pi/NT)
for eps in (0.05,0.02): print('eps',eps,'P_N spatial dofs ~ %.2e'%(2*((Se/(nup*eps))*dA).sum()/np.pi**2))
for rr in (1.05,1.2,1.5,2,3,5,8,20,47):
  i=np.searchsorted(rq,rr); print(' r=%.2f  sup(e-a)+ %.3f  M_needed(eps=.05) %d'%(rq[i],Se[i].max(),int(np.sqrt(Se[i].max()/(nup*0.05))*rq[i])))
