# 586: m=0 as a 1D velocity problem:  u_t = nu(u'' + u'/r - u/r^2) - F(r,t),  F = <Obar u_r + omega Ubar_r>_theta (m!=0 perturbation only)
import os,sys,numpy as np
os.chdir('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412')
sys.argv=['i','/tmp/R48M176/orbit.npz','6,10,176,10,G8:2:24:3,Z8.0:96','none']
g={'__file__':os.path.abspath('integ5.py'),'__name__':'x'}; exec(open('integ5.py').read().split("for k in range(-KO, KO + 1):")[0],g)
for k_ in ('rq','ri','mv','KG','z_','bz','ur_','Om','NTG','core'): globals()[k_]=g[k_]
br=g['br']; ur_b=g['ur_']   # ur_ already includes base at KG
f='/tmp/c48S.bin'; h=np.fromfile(f,np.int64,10); nb,nq,MM,NTGe,KO,M,K,NST,ND,KB=h; NM=MM+1; H=0.1; nu=0.04; RO=48.
d=np.memmap(f,np.float64,'r'); o=10+3+M+3*M*M+ND; rqe=1/np.array(d[o:o+nq]); o+=nq; Bd=[np.array(d[o+k*nq*nb:o+(k+1)*nq*nb]).reshape(nq,nb) for k in range(3)]
assert np.allclose(rqe,rq)
ks=np.arange(z_.shape[0])-KG; zb=z_.copy(); zb[KG]+=g['bz'][KG]
mvi=mv.astype(int)
def base_m(t,F):  # (m_index over mv, r) at time t
  return (F*np.exp(1j*ks*Om*t)[:,None,None]).sum(0)
YS=np.load('/tmp/phallS.npy'); mp=np.arange(NM)
def pert(y):  # perturbation u_r_m, omega_m, m=0..MM
  P0=Bd[0]@y; P1=Bd[1]@y; P2=Bd[2]@y; w=-(P2+P1*ri[:,None]-(mp**2)[None,:]*P0*ri[:,None]**2); ur=1j*mp[None,:]*P0*ri[:,None]; return ur,w,-P1
def forcing(t,y):
  ur,w,_=pert(y); Ob=base_m(t,zb); Ub=base_m(t,ur_b)   # (len(mv), nq)
  F=np.zeros(nq,complex)
  for j,m in enumerate(mvi):
    if m==0 or abs(m)>MM: continue
    # contribution sum over perturbation m' = -m:  base_m * pert_{-m};  pert_{-m} = conj(pert_m) for real fields
    pm=-m; pu=ur[:,pm] if pm>0 else np.conj(ur[:,-pm]); pw=w[:,pm] if pm>0 else np.conj(w[:,-pm])
    F+=Ob[j]*pu+Ub[j]*pw
  return F.real
o_=np.argsort(rq); rs=rq[o_]
# 1D grid
N=1500; x=np.linspace(0,1,N); r=1+(RO-1)*x**2; dr=np.diff(r)
def lapop():
  A=np.zeros((N,N))
  for i in range(1,N-1):
    hm,hp=r[i]-r[i-1],r[i+1]-r[i]; a=2/(hm*(hm+hp)); c=2/(hp*(hm+hp)); b=-a-c
    A[i,i-1]=a-1/(r[i]*(hm+hp)); A[i,i+1]=c+1/(r[i]*(hm+hp)); A[i,i]=b-1/r[i]**2
  return A
L=nu*lapop()
oo=np.argsort(rq); last=oo[-16:]; xl=rq[last]; al,bl=xl.min(),xl.max(); cl=(al+bl)/2; hl=(bl-al)/2+1e-9; Vl=np.polynomial.legendre.legvander((xl-cl)/hl,15)
uR0=lambda y: np.real(-np.polynomial.legendre.Legendre(np.linalg.solve(Vl,(Bd[1]@y)[last,0] if False else (Bd[0]@y)[last,0])).deriv()((RO-cl)/hl)/hl)
GS=float(os.environ.get('GSC','1')); uR=lambda y: GS*uR0(y)
_,_,ut0=pert(YS[0]); u=np.interp(r,rs,np.real(ut0[o_,0])); u[0]=0; u[-1]=uR(YS[0])
sub=10; dt=H/sub; I=np.eye(N); Aim=I-0.5*dt*L; Aex=I+0.5*dt*L
Aim[0]=0; Aim[0,0]=1; Aim[-1]=0; Aim[-1,-1]=1; LU=np.linalg.inv(Aim)
Fprev=np.interp(r,rs,forcing(0,YS[0])[o_])
for n in range(NST):
  Fn=np.interp(r,rs,forcing((n+1)*H,YS[n+1])[o_])
  for s_ in range(sub):
    a=(s_+0.5)/sub; Fm=(1-a)*Fprev+a*Fn
    rhs=Aex@u-dt*Fm; rhs[0]=0; rhs[-1]=(1-(s_+1)/sub)*uR(YS[n])+((s_+1)/sub)*uR(YS[n+1]); u=LU@rhs
  Fprev=Fn
  if (n+1)%41==0:
    _,_,ute=pert(YS[n+1]); ue=np.interp(r,rs,np.real(ute[o_,0])); s=r<10
    print('t=%.1f  m0 u_theta rel err r<10: %.2e  (|u0| %.3e)'%((n+1)*H,np.linalg.norm((u-ue)[s]*np.sqrt(r[s]*np.gradient(r)[s]))/np.linalg.norm(ue[s]*np.sqrt(r[s]*np.gradient(r)[s])),abs(ue[s]).max()),flush=True)
