import os,sys,numpy as np
os.chdir('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412')
sys.argv=['i',os.environ['ORBF'],os.environ['SZ'],'none']
g={'__file__':os.path.abspath('integ5.py'),'__name__':'x'};exec(open('integ5.py').read().split("if __name__")[0],g)
c_,mv,KG,core,Om=[g[k] for k in ('c_','mv','KG','core','Om')]
print('c_',c_.shape,'KG',KG,'Om',Om,'T',2*np.pi/Om)
r=np.linspace(2,48,47); P0=np.tensordot(c_,core.basis.eval(r,0),axes=([2],[1])); P1=np.tensordot(c_,core.basis.eval(r,1),axes=([2],[1]))  # (k,m,r) psi, dpsi/dr
k0=KG
def field(kk,th):
  E=np.exp(1j*np.outer(mv,np.atleast_1d(th)))  # (m,th)
  ps=np.einsum('mr,mt->rt',P0[kk],E); dps=np.einsum('mr,mt->rt',P1[kk],E); dth=np.einsum('mr,mt->rt',1j*mv[:,None]*P0[kk],E)
  return ps,dps,dth
np.save('/tmp/mw_dump.npy',dict(c=c_,mv=mv,KG=KG))
th=np.linspace(-0.6,0.6,241)
ps,dps,dth=field(k0,th)
# velocity: u_r = (1/r) dpsi/dth, u_th = -dpsi/dr ; (real parts; reconstruct convention check via far-field)
ur=(dth/r[:,None]).real; ut=(-dps).real
ux=ur*np.cos(th)[None]-ut*np.sin(th)[None]
print('check ux at r=48 off-axis (|th|=0.6):',ux[-1,0],ux[-1,-1])
for i in range(0,47,4):
  prof=ux[i]; Ue=0.5*(prof[0]+prof[-1]); d=Ue-prof; ud=d.max(); y=r[i]*np.sin(th)
  b=np.trapezoid(d,y)/(ud*np.sqrt(np.pi)); print('r=%4.0f  U_edge %.3f  u_d %.3f  b %.2f  u_d*b*sqrt(pi) %.3f  u_d*sqrt(r) %.3f'%(r[i],Ue,ud,b,ud*b*np.sqrt(np.pi),ud*np.sqrt(r[i])))
