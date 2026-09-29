# tail_: few-second INDICATIVE grid sups of orbit fields (FD orbit, K=3). Not rigorous.
import numpy as np
X=np.load('orbit_Re50_64x32_R100_K3.npy'); Nr,Nt,K,Rn,a=64,32,3,100.0,0.75
n=Nr*Nt; D,Om,Re=X[-3:]; print('D,Om,Re',D,Om,Re)
xi=np.linspace(0,np.log(Rn),Nr); r=np.exp(xi); ph=2*np.pi*np.arange(Nt)/Nt
th=ph-a*np.sin(ph); gp=1-a*np.cos(ph); h=xi[1]-xi[0]; dp=ph[1]-ph[0]
ps=[X[2*n*k:2*n*k+n].reshape(Nr,Nt) for k in range(K+1)]
om=[X[2*n*k+n:2*n*(k+1)].reshape(Nr,Nt) for k in range(K+1)]
for k in range(K+1): print('k',k,'max|psi_k| %.3e max|om_k| %.3e L2om %.3e'%(abs(ps[k]).max(),abs(om[k]).max(),np.linalg.norm(om[k])/np.sqrt(n)))
print('psi0 at r=Rn row (sample):',ps[0][-1,[0,8,16,24]].real)
def dxi(f): g=np.gradient(f,h,axis=0,edge_order=2); return g
def dth(f): return (np.roll(f,-1,1)-np.roll(f,1,1))/(2*dp)/gp[None,:]
aU=G=Gs=wall=0
R=r[:,None]
for t in np.linspace(0,2*np.pi,96,endpoint=False):
  P=ps[0].real+sum(2*(ps[k]*np.exp(1j*k*t)).real for k in range(1,K+1))
  W=om[0].real+sum(2*(om[k]*np.exp(1j*k*t)).real for k in range(1,K+1))
  ur=dth(P)/R; ut=-dxi(P)/R
  # add free stream if psi is perturbation: detect by magnitude at far row
  sp=np.hypot(ur,ut); aU=max(aU,sp.max())
  # gradient in polar: d/dr=(1/r)d_xi, (1/r)d_th
  urr=dxi(ur)/R; urt=dth(ur)/R-ut/R; utr=dxi(ut)/R; utt=dth(ut)/R+ur/R
  A=np.stack([[urr,urt],[utr,utt]])
  s11,s22,s12=urr,utt,0.5*(urt+utr)
  lmin=0.5*(s11+s22)-np.sqrt(0.25*(s11-s22)**2+s12**2)
  Gs=max(Gs,(-lmin).max())
  opn=np.sqrt(0.5*(urr**2+urt**2+utr**2+utt**2)+np.sqrt(0.25*(urr**2+urt**2+utr**2+utt**2)**2-(urr*utt-urt*utr)**2))
  G=max(G,opn[1:].max()); wall=max(wall,abs(W[0]).max())
print('a=sup|U| %.3f  G(interior) %.3f  G_s %.3f  sup|om_wall| %.3f'%(aU,G,Gs,wall))
# M*: need nu*(m/r)^3 > |grad omega| pointwise  =>  M*(r)= r*(sup_{t,theta}|grad om|/nu)^(1/3)
nu=2/50.; gw=np.zeros(Nr)
for t in np.linspace(0,2*np.pi,96,endpoint=False):
  W=om[0].real+sum(2*(om[k]*np.exp(1j*k*t)).real for k in range(1,K+1))
  g=np.hypot(dxi(W)/R,dth(W)/R).max(1); gw=np.maximum(gw,g)
Ms=r*(gw/nu)**(1/3)
i=Ms.argmax(); print('sup|grad om| %.2f at r=%.2f; wall %.2f; M*=max_r r(|grad om|/nu)^(1/3)= %.1f at r=%.2f'%(gw.max(),r[gw.argmax()],gw[0],Ms.max(),r[i]))
for rr in [1,1.5,2,3,5,10,30,100]:
  j=abs(r-rr).argmin(); print('  r=%.1f |grad om|=%.3e M*(r)=%.1f'%(r[j],gw[j],Ms[j]))
print('grid theta-resolution: Nt/2/g\' min %.1f max %.1f'%(Nt/2/gp.max(),Nt/2/gp.min()))
# harmonic decay ratios
for k in range(1,K): print('ratio om L2 k%d->k%d %.3f ; sup %.3f'%(k,k+1,np.linalg.norm(om[k+1])/np.linalg.norm(om[k]),abs(om[k+1]).max()/abs(om[k]).max()))
print('per-harmonic sup|u_k|, sup|grad u_k| (complex amplitude, grid):')
aj=[];Gj=[]
for k in range(K+1):
  P=ps[k]; ur=dth(P)/R; ut=-dxi(P)/R
  if k==0: ur=ur-np.cos(th)[None,:]; ut=ut+np.sin(th)[None,:]   # subtract e1
  g=np.sqrt(abs(dxi(ur)/R)**2+abs(dth(ur)/R-ut/R)**2+abs(dxi(ut)/R)**2+abs(dth(ut)/R+ur/R)**2)
  aj.append(np.hypot(abs(ur),abs(ut)).max()); Gj.append(g.max()); print('  k%d a_k %.3e G_k(Frob) %.3e'%(k,aj[-1],Gj[-1]))
rho=np.sqrt(aj[1]/aj[3]); rg=np.sqrt(Gj[1]/Gj[3]); print('fitted rho_a %.2f rho_G %.2f'%(rho,rg))
S=lambda c,q:c/(q-1)
print('tail sums j>=4 (geometric extrap): a %.2e G %.2e'%(S(aj[3],rho),S(Gj[3],rg)))
print('off-diag coupling: 2*sum_{j>=1} a_j = %.3f ; 2*sum G_j = %.3f'%(2*(sum(aj[1:])+S(aj[3],rho)),2*(sum(Gj[1:])+S(Gj[3],rg))))
for k0 in [50,52,57]: print(' cross-cut j>=%d a~%.1e'%(k0-3,aj[3]*rho**-(k0-6)))
