# 577: strong check  d/dt w_dot = nu Lap w_dot - (Ubar.grad w_dot + u_dot.grad Obar)  at t=0, pointwise (rq, theta)
import os,sys,numpy as np
os.chdir('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412')
sys.argv=['i',os.environ['ORBF'],os.environ['SZ'],'none']
g={'__file__':os.path.abspath('integ5.py'),'__name__':'x'};exec(open('integ5.py').read().split("if __name__")[0],g)
c_,mv,KG,core,Om,rq,NTG,bg=[g[k] for k in ('c_','mv','KG','core','Om','rq','NTG','bg')]
ks=np.arange(c_.shape[0])-KG
ps=[np.tensordot(c_,core.basis.eval(rq,dd),axes=([2],[1])) for dd in range(5)]
_D=core._derive(ps[:4],rq); ur,ut=_D[0],_D[1]
lapz=None
# Laplacian of omega via psi derivatives: omega = -(p2 + p1/r - m^2 p0/r^2); need Lap omega = omega_rr + omega_r/r - m^2 omega/r^2
p0,p1,p2,p3,p4=ps; r=rq; m=mv[None,:,None].astype(float)
w=-(p2+p1/r-m**2*p0/r**2)
wr_=-(p3+p2/r-p1/r**2-m**2*p1/r**2+2*m**2*p0/r**3)
wrr=-(p4+p3/r-2*p2/r**2+2*p1/r**3-m**2*p2/r**2+4*m**2*p1/r**3-6*m**2*p0/r**4)
lap=wrr+wr_/r-m**2*w/r**2
f1=(1j*ks*Om)[:,None,None]; f2=-(ks*Om)[:,None,None]**2
def phys(F):  # (m, r) spectral -> (r, theta)
  A=np.zeros((NTG,len(r)),complex); A[np.mod(mv.astype(int),NTG)]+=F; return np.real(np.fft.ifft(A,axis=0)*NTG).T
wd=phys((f1*w).sum(0)); wdd=phys((f2*w).sum(0)); lapd=phys((f1*lap).sum(0))
wdr=phys((f1*wr_).sum(0)); wdt=phys((f1*1j*m*w/r).sum(0))   # (1/r) d_theta
udr=phys((f1*ur).sum(0)); udt=phys((f1*ut).sum(0))
Ur,Ut,Or,Ot=bg(0.0)     # (r,theta): background velocity and grad Omega (r, theta/r components)
nu=0.04
res=wdd-(nu*lapd-(Ur*wdr+Ut*wdt)-(udr*Or+udt*Ot))
for r0,r1 in ((1,1.1),(1.1,1.5),(1.5,3),(3,10),(10,30),(30,48.1)):
  s=(rq>=r0)&(rq<r1); print('r %g-%g  |res|/|wdd| %.3e   |wdd| %.3e'%(r0,r1,np.linalg.norm(res[s])/np.linalg.norm(wdd[s]),np.linalg.norm(wdd[s])))
