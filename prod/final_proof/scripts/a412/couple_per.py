# 565: coupled disc (integ8c, psi-Galerkin, ext DtN at RO) + wake strip (strip.py) linear perturbation run over a half period.
#  Picard iteration on the exchange: disc -> strip (vorticity in overlap r<=RO, exterior potential velocity for r>RO);
#  strip -> disc (BS velocity of strip vorticity in r>RO, evaluated at disc quadrature points) as a sampled forcing u.grad(Omega).
import numpy as np, os, sys, subprocess, time
sys.path.insert(0,'/home/claude/work'); from stripbase import make; from strip import nu
EXE=os.environ.get('CEXE','/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ8c')
f=sys.argv[1]; RO=float(sys.argv[2]); NIT=int(sys.argv[3]) if len(sys.argv)>3 else 2; tag=os.path.basename(f)
h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
d=np.memmap(f,np.float64,'r'); o=10; s3=np.array(d[o:o+3]); Om,_,H=s3; o+=3+M+3*M*M+ND; ri=np.array(d[o:o+nq]); o+=nq
Bd=[np.array(d[o+k*nq*nb:o+(k+1)*nq*nb]).reshape(nq,nb) for k in range(4)]; o+=4*nq*nb+nb*nq+NM
o+=NM*2*nb*nb; sz=nq*NTG; Cre=np.zeros((KO+1,4,sz)); Cim=np.zeros((KO+1,4,sz))
for k in range(KO+1):
  for j in range(4): Cre[k,j]=d[o:o+sz]; o+=sz; Cim[k,j]=d[o:o+sz]; o+=sz
rq=1/ri; mv=np.arange(NM); cm=np.where(mv==0,1,2); thq=2*np.pi*np.arange(NTG)/NTG
def bg(t,j): return sum(Cre[k,j]*np.cos(k*Om*t)-Cim[k,j]*np.sin(k*Om*t) for k in range(KO+1)).reshape(nq,NTG)
B0,B1,B2=Bd[0],Bd[1],Bd[2]
def profiles(y):  # y (nb,NM): per-m radial profiles at quad radii
  P0=B0@y; P1=B1@y; P2=B2@y; w=-(P2+P1*ri[:,None]-(mv**2)[None,:]*P0*ri[:,None]**2)
  return P0,P1,w
o_=np.argsort(rq); rs=rq[o_]
def eval_pts(prof,r,th):   # real field sum_m c_m Re(prof_m(r) e^{im th}) at arbitrary points (r inside disc)
  pr=np.array([np.interp(r,rs,prof[o_,m].real)+1j*np.interp(r,rs,prof[o_,m].imag) for m in range(NM)])  # (NM, npts)
  return np.real((cm[:,None]*pr*np.exp(1j*mv[:,None]*th[None,:])).sum(0))
def ext_vel(P0,r,th):    # exterior potential velocity for r>RO from psi_m(RO) continuation psi_m(r)=psi_m(RO)(RO/r)^m (m>=1), m=0 swirl from Gamma
  iR=np.argmin(abs(rq-RO)); pR=P0[iR]; m=mv[1:,None]
  ps=pR[1:,None]*(RO/r[None,:])**m; e=np.exp(1j*m*th[None,:])
  ur=np.real((cm[1:,None]*(1j*m/r[None,:])*ps*e).sum(0)); ut=np.real((cm[1:,None]*(m/r[None,:])*ps*e).sum(0))   # u_r=(1/r)psi_th, u_th=-psi_r
  ut=ut+np.real(-P1[iR,0])*RO/r      # m=0 swirl: u_th(r)=u_th(RO) RO/r (circulation of the disc perturbation)
  return ur,ut
S=make(x0=36.,x1=200.,Y=12.,h=0.25); Rs=np.hypot(S.X,S.Yg); Ts=np.arctan2(S.Yg,S.X); inD=Rs<=RO; out=~inD
# big BS grid for feedback: covers disc + strip
from strip import Strip
BG=Strip(x0=-RO,x1=200.,Y=RO,h=0.25); bx0=np.argmin(abs(BG.x-36)); by0=np.argmin(abs(BG.y+12))
XQ=rq[:,None]*np.cos(thq)[None,:]; YQ=rq[:,None]*np.sin(thq)[None,:]
from scipy.interpolate import RegularGridInterpolator as RGI
def run_disc(fs=None):
  env=dict(os.environ,DUMPALL='/tmp/dump_%s.bin'%tag)
  if fs is not None: env['FSTEP']=fs
  subprocess.run([EXE,f,'/tmp/cl_%s.bin'%tag],env=env,capture_output=True)
  A=np.fromfile('/tmp/dump_%s.bin'%tag).reshape(NST,2,nb*NM); return [(a[0]+1j*a[1]).reshape(nb,NM) for a in A]
y0=np.fromfile(f,np.float64)[-2*nb*NM:]; Y0=(y0[:nb*NM]+1j*y0[nb*NM:]).reshape(nb,NM)
states=run_disc(); t0=time.time()
for it in range(NIT):
  z=np.zeros_like(S.X)
  if os.environ.get('ZPHASE'): z=sum(2*np.real(1j*k*S.Om*S.wb[k]) for k in range(1,len(S.wb)))   # strip part of the phase mode: d/dt omega_W at t=0
  fsamp=np.zeros((NST+1,nq,NM),complex); dt=H/2
  for n in range(NST):
    yn=Y0 if n==0 else states[n-1]; P0,P1,w=profiles(yn)
    z[inD]=eval_pts(w,Rs[inD],Ts[inD])          # overlap: disc vorticity
    ur,ut=ext_vel(P0,Rs[out],Ts[out]); ue=np.zeros_like(S.X); ve=np.zeros_like(S.X)
    ue[out]=ur*np.cos(Ts[out])-ut*np.sin(Ts[out]); ve[out]=ur*np.sin(Ts[out])+ut*np.cos(Ts[out])
    zo=np.where(out,z,0.0); ub,vb=S.bs(zo)   # strip's own (r>RO) induced velocity on strip; disc part via ext_vel
    t=n*H
    for sub in range(2):
      zn=S.step(z,t,dt,uext=(ue-ub+S.bs(np.where(out,z,0))[0]*0+ub,ve)) if False else S.step(z,t,dt,uext=(ue,ve))
      zn[inD]=z[inD]; z=zn; t+=dt
    # feedback: BS of strip vorticity in r>RO at disc quadrature points
    Zb=np.zeros_like(BG.X); Zb[bx0:bx0+S.nx,by0:by0+S.ny]=np.where(out,z,0.0); ub2,vb2=BG.bs(Zb)
    iu=RGI((BG.x,BG.y),ub2); iv=RGI((BG.x,BG.y),vb2); pts=np.stack([XQ.ravel(),YQ.ravel()],1)
    UX=iu(pts).reshape(nq,NTG); UY=iv(pts).reshape(nq,NTG)
    tt=(n+1)*H; UR=UX*np.cos(thq)+UY*np.sin(thq); UT=-UX*np.sin(thq)+UY*np.cos(thq)
    F=UR*bg(tt,2)+UT*bg(tt,3)      # u.grad(Omega): bgc[2]=Omega_r, bgc[3]=Omega_th/r
    fsamp[n+1]=np.fft.rfft(F,axis=1)[:,:NM]/NTG
  P0,P1,w=profiles(states[-1]); iR=np.argmin(abs(rq-RO))
  print('disc Gamma(RO)=%.4f  strip circulation (r>RO) %.4f  overlap %.4f'%(2*np.pi*RO*np.real(-P1[iR,0]),(z*out).sum()*S.h**2,(z*inD).sum()*S.h**2),flush=True)
  if os.environ.get('DIAG'): sys.exit()
  with open('/tmp/fs_%s.bin'%tag,'wb') as fh:
    np.array([NST+1,nq,NM],np.int64).tofile(fh)
    for j in range(NST+1): np.ascontiguousarray(fsamp[j].real).tofile(fh); np.ascontiguousarray(fsamp[j].imag).tofile(fh)
  new=run_disc('/tmp/fs_%s.bin'%tag)
  dlt=np.linalg.norm(new[-1]-states[-1])/np.linalg.norm(new[-1]); states=new
  print('iter %d: change of final disc state %.2e  (|feedback forcing| max %.2e)  %.0fs'%(it,dlt,abs(fsamp).max(),time.time()-t0),flush=True)
np.save('/tmp/cfinal_%s.npy'%tag,states[-1])
import shutil; shutil.copy('/tmp/cl_%s.bin'%tag,'/tmp/cpl_final_%s.bin'%tag)
