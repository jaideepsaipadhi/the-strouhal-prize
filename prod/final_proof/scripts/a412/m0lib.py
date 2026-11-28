# 586: 1D m=0 velocity solver as a library.  forcing from m!=0 perturbation states; edge data u_theta(R,t) = Gamma(R,t)/(2 pi R)
import os,sys,numpy as np
_cwd=os.getcwd(); os.chdir('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412')
_argv=sys.argv; sys.argv=['i','/tmp/R48M176/orbit.npz','6,10,176,10,G8:2:24:3,Z8.0:96','none']
_g={'__file__':os.path.abspath('integ5.py'),'__name__':'x'}; exec(open('integ5.py').read().split("for k in range(-KO, KO + 1):")[0],_g)
sys.argv=_argv; os.chdir(_cwd)
rq=_g['rq']; ri=_g['ri']; mvB=_g['mv'].astype(int); KG=_g['KG']; OmB=_g['Om']
zb=_g['z_'].copy(); zb[KG]+=_g['bz'][KG]; ubr=_g['ur_']; ksB=np.arange(zb.shape[0])-KG
class M0:
  def __init__(s,f,RO=48.,nu=0.04,H=0.1,N=1500,sub=10):
    h=np.fromfile(f,np.int64,10); s.nb,s.nq,MM=h[0],h[1],h[2]; s.NM=MM+1; s.NST=h[7]; M_,ND=h[5],h[8]
    d=np.memmap(f,np.float64,'r'); o=10+3+M_+3*M_*M_+ND; assert np.allclose(1/np.array(d[o:o+s.nq]),rq); o+=s.nq
    s.Bd=[np.array(d[o+k*s.nq*s.nb:o+(k+1)*s.nq*s.nb]).reshape(s.nq,s.nb) for k in range(3)]
    o2=o+4*s.nq*s.nb; Pw=np.array(d[o2:o2+s.nb*s.nq]).reshape(s.nb,s.nq); jj=np.argmax(abs(s.Bd[0]),axis=1); s.wr=Pw[jj,np.arange(s.nq)]/s.Bd[0][np.arange(s.nq),jj]
    s.RO,s.nu,s.H,s.sub=RO,nu,H,sub; s.o_=np.argsort(rq); s.rs=rq[s.o_]
    x=np.linspace(0,1,N); s.r=1+(RO-1)*x**2; r=s.r; A=np.zeros((N,N))
    for i in range(1,N-1):
      hm,hp=r[i]-r[i-1],r[i+1]-r[i]; a=2/(hm*(hm+hp)); c=2/(hp*(hm+hp))
      A[i,i-1]=a-1/(r[i]*(hm+hp)); A[i,i+1]=c+1/(r[i]*(hm+hp)); A[i,i]=-a-c-1/r[i]**2
    L=nu*A; dt=H/sub; I=np.eye(N); Aim=I-0.5*dt*L; s.Aex=I+0.5*dt*L; Aim[0]=0; Aim[0,0]=1; Aim[-1]=0; Aim[-1,-1]=1; s.LU=np.linalg.inv(Aim); s.dt=dt
    # m=0 fit: psi_0 coefficients from u_theta at quad points (velocity LSQ):  -B1 c = u
    W=np.sqrt(s.wr); s.Pfit=np.linalg.pinv(-s.Bd[1]*W[:,None]); s.W=W
  def forcing(s,t,y):
    mp=np.arange(s.NM); P0=s.Bd[0]@y; P1=s.Bd[1]@y; P2=s.Bd[2]@y; w=-(P2+P1*ri[:,None]-(mp**2)[None,:]*P0*ri[:,None]**2); ur=1j*mp[None,:]*P0*ri[:,None]
    e=np.exp(1j*ksB*OmB*t)[:,None,None]; Ob=(zb*e).sum(0); Ub=(ubr*e).sum(0); F=np.zeros(s.nq,complex)
    for j,m in enumerate(mvB):
      if m==0 or abs(m)>=s.NM: continue
      pm=-m; pu=ur[:,pm] if pm>0 else np.conj(ur[:,-pm]); pw=w[:,pm] if pm>0 else np.conj(w[:,-pm]); F+=Ob[j]*pu+Ub[j]*pw
    return np.interp(s.r,s.rs,F.real[s.o_])
  def run(s,states,uR,y0):   # states[n] at t=nH (n=0..NST); uR[n] edge data; returns table of psi_0 coefficient vectors
    u=np.interp(s.r,s.rs,np.real(-(s.Bd[1]@y0)[s.o_,0])); u[0]=0; u[-1]=uR[0]
    tab=[y0[:,0].copy()]; Fp=s.forcing(0,states[0])
    for n in range(s.NST):
      Fn=s.forcing((n+1)*s.H,states[n+1])
      for k in range(s.sub):
        a=(k+0.5)/s.sub; rhs=s.Aex@u-s.dt*((1-a)*Fp+a*Fn); rhs[0]=0; rhs[-1]=(1-(k+1)/s.sub)*uR[n]+((k+1)/s.sub)*uR[n+1]; u=s.LU@rhs
      Fp=Fn; uq=np.interp(rq,s.r,u); tab.append(s.Pfit@(uq*s.W))
    return np.array(tab)
def write_table(fn,A):
  with open(fn,'wb') as f: np.array([A.shape[0]],np.int64).tofile(f); np.c_[A.real.ravel(),A.imag.ravel()].ravel().tofile(f)
