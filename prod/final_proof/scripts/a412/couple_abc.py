# 575: linearised gal+W coupled map: disc (integ9c CVEC dtn1 + OSEEN row B + ABC affine row A from the exterior vorticity's induced psi)
#      + wake strip (exterior perturbation vorticity, Oseen-like advection by W base, source -u.grad(Omega_W)).  Picard over the window.
import numpy as np, os, sys, subprocess, time
sys.path.insert(0,'/home/claude/work'); from stripbase import make
EXE='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ9c'
f=sys.argv[1]; RO=float(sys.argv[2]); NIT=int(sys.argv[3]); cv=sys.argv[4]; out=sys.argv[5]
h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
d=np.memmap(f,np.float64,'r'); o=10; Om,_,H=np.array(d[o:o+3]); o+=3+M+3*M*M+ND; ri=np.array(d[o:o+nq]); o+=nq
Bd=[np.array(d[o+k*nq*nb:o+(k+1)*nq*nb]).reshape(nq,nb) for k in range(3)]
rq=1/ri; mv=np.arange(NM); cm=np.where(mv==0,1,2); o_=np.argsort(rq)
CV=open(cv,'rb'); piv=np.fromfile(CV,np.int64,NM); CV.seek(8*NM+8*2*NM*nb); v0p=np.fromfile(CV,np.float64,1)[0]
y0=np.fromfile(f,np.float64)[-2*nb*NM:]; Y0=(y0[:nb*NM]+1j*y0[nb*NM:]).reshape(nb,NM)
S=make(x0=36.,x1=float(os.environ.get('X1','200')),Y=float(os.environ.get('SY','12')),h=float(os.environ.get('SH','0.25'))); Rs=np.hypot(S.X,S.Yg); Ts=np.arctan2(S.Yg,S.X); inD=Rs<=RO-float(os.environ.get('DOV','0')); out_=Rs>RO   # 580: disc vorticity handed over only for r<=RO-DOV; strip owns the annulus
Ro=Rs[out_]; To=Ts[out_]
Wf=np.clip((Rs-RO)/S.h+0.5,0,1); ob=Wf>0; Rb=Rs[ob]; Tb=Ts[ob]; Em=(RO/Rb)[None,:]**mv[1:,None]*np.exp(-1j*mv[1:,None]*Tb[None,:])/(2*mv[1:,None])*Wf[ob][None,:]; A2=S.h**2/(2*np.pi)   # 579: fractional cut-cell weights
def psi_ind(z): return np.r_[0,(Em@z[ob])*A2]            # psi_ind,m(R), m=0..MM (m=0 unused)
def profiles(y):
  P0=Bd[0]@y; P1=Bd[1]@y; w=-(Bd[2]@y+P1*ri[:,None]-(mv**2)[None,:]*P0*ri[:,None]**2); return P0,P1,w
rs=rq[o_]
_EVP={}
def eval_pts(prof,r,th):   # 589: cached linear-interp weights in r and e^{im theta} factors
  key=(len(r),float(r[0]),float(th[0]))
  if key not in _EVP:
    from scipy.sparse import csr_matrix
    j=np.clip(np.searchsorted(rs,r)-1,0,len(rs)-2); a=(r-rs[j])/(rs[j+1]-rs[j]); a=np.clip(a,0,1); n_=len(r)
    Wm=csr_matrix((np.r_[1-a,a],(np.r_[np.arange(n_),np.arange(n_)],np.r_[j,j+1])),shape=(n_,len(rs)))
    _EVP[key]=(Wm,(cm[:,None]*np.exp(1j*mv[:,None]*th[None,:])).T)
  Wm,Ex=_EVP[key]; pr=Wm@prof[o_,:]          # (npts, NM)
  return np.real((pr*Ex).sum(1))
def eval_pts_old(prof,r,th):
  pr=np.array([np.interp(r,rs,prof[o_,m].real)+1j*np.interp(r,rs,prof[o_,m].imag) for m in range(NM)])
  return np.real((cm[:,None]*pr*np.exp(1j*mv[:,None]*th[None,:])).sum(0))
iR=np.argmin(abs(rq-RO))
o2=10+3+M+3*M*M+ND+nq+4*nq*nb; Pw=np.array(d[o2:o2+nb*nq]).reshape(nb,nq); jj=np.argmax(abs(Bd[0]),axis=1); wr=Pw[jj,np.arange(nq)]/Bd[0][np.arange(nq),jj]
def psi_disc_(y):
  P0,P1,w=profiles(y); return np.r_[0,((w[:,1:]*((rq/RO)[:,None]**mv[None,1:])*wr[:,None]).sum(0))/(2*mv[1:])]
DEC=bool(os.environ.get('DECOMP')); RC=RO-float(os.environ.get('DOV','0'))
if DEC: S.bsmask=(Rs>RC).astype(float)
GKC=bool(os.environ.get('GKCONS'))
if GKC:
  S.cons=True; S.ownmask=(Rs>RC).astype(float); INm=np.zeros_like(Rs,bool); INm[1:-1,1:-1]=True; OWN=INm&(Rs>RC); ANN=OWN&(Rs<=RO)
  GamM=lambda z,m: z[m].sum()*S.h**2
_EVD={}
def ext_vel_dec(y,r,th):   # 589: cached multipole matrices (same point set every call)
  key=(len(r),float(r[0]),float(th[0]))
  if key not in _EVD:
    m=mv[1:,None]; E=(RC/r[None,:])**m*np.exp(1j*m*th[None,:]); _EVD[key]=(2*(1j*m/r[None,:])*E, 2*(m/r[None,:])*E, 1/(2*np.pi*r))
  Ar,At,sw=_EVD[key]; P0_,P1_,w_=profiles(y); sel=rq<RC
  pm=((w_[sel][:,1:]*((rq[sel]/RC)[:,None]**mv[None,1:])*wr[sel][:,None]).sum(0))/(2*mv[1:]); G=2*np.pi*(np.real(w_[sel,0])*wr[sel]).sum()
  return np.real(pm@Ar), np.real(pm@At)+G*sw
def ext_vel_dec_old(y,r,th):   # 582: field of the disc-owned vorticity (r<RC) at r>RC: multipoles from RC
  P0_,P1_,w_=profiles(y); sel=rq<RC; m=mv[1:,None]
  pm=((w_[sel][:,1:]*((rq[sel]/RC)[:,None]**mv[None,1:])*wr[sel][:,None]).sum(0))/(2*mv[1:]); G=2*np.pi*(np.real(w_[sel,0])*wr[sel]).sum()
  ps=pm[:,None]*(RC/r[None,:])**m; e=np.exp(1j*m*th[None,:])
  ur=np.real((2*(1j*m/r[None,:])*ps*e).sum(0)); ut=np.real((2*(m/r[None,:])*ps*e).sum(0))+G/(2*np.pi*r)
  return ur,ut
def ext_vel(y,P1,pind,r,th):   # exterior potential field of the DISC vorticity only: psi_d,m(R) = psi_m(R) - psi_ind,m(R)
  pd=(psi_disc_(y)[1:] if os.environ.get('EXTBS') else v0p*y[piv[1:],mv[1:]]-pind[1:]); m=mv[1:,None]; ps=pd[:,None]*(RO/r[None,:])**m; e=np.exp(1j*m*th[None,:])
  ur=np.real((2*(1j*m/r[None,:])*ps*e).sum(0)); ut=np.real((2*(m/r[None,:])*ps*e).sum(0)); ut=ut+np.real(-P1[iR,0])*RO/r
  return ur,ut
from scipy.interpolate import RegularGridInterpolator as RGI
NTH=512; thc=2*np.pi*np.arange(NTH)/NTH; dl=0.25; lam=1/(2*0.04)
P1x=(RO+dl)*np.cos(thc); P1y=(RO+dl)*np.sin(thc); P2x=(RO+2*dl)*np.cos(thc); P2y=(RO+2*dl)*np.sin(thc)
mask=(P2x>=S.x[0]+0.5)&(abs(P2y)<=S.y[-1]-0.5)&(P1x>=S.x[0]+0.5)
def omR(y):  # disc omega(R, theta) on the ring
  P0,P1,w=profiles(y); wr=w[iR]; return np.real((cm[:,None]*wr[:,None]*np.exp(1j*mv[:,None]*thc[None,:])).sum(0))
def gB(z,y,yprev):
  I=RGI((S.x,S.y),z,bounds_error=False,fill_value=0.0); z1=I(np.c_[P1x,P1y]); z2=I(np.c_[P2x,P2y])
  w0=omR(y); wt=(w0-omR(yprev))/H; wr_s=(-3*w0+4*z1-z2)/(2*dl); X=lam*(np.cos(thc)-1)*w0-wt
  g=np.where(mask,wr_s-X,0.0); return np.fft.fft(g)[:NM]/NTH
def run_disc(Q):
  with open('/tmp/abq.bin','wb') as fh: np.array([NST+1],np.int64).tofile(fh); np.c_[Q.real.ravel(),Q.imag.ravel()].ravel().tofile(fh)
  env=dict(os.environ,DUMPALL='/tmp/abd.bin',ABC='/tmp/abq.bin',CVEC=cv,OSEEN=str(RO))
  if os.environ.get('GEXF'): env['GBC']=os.environ['GEXF']
  if os.environ.get('PSI0K') or os.environ.get('M01D'):
    with open('/tmp/ab0k.bin','wb') as fh: np.array([NST+1],np.int64).tofile(fh); np.c_[A0.real,A0.imag].ravel().tofile(fh)
    env['GBC']='/tmp/ab0k.bin'
  if os.environ.get('KELVIN') and GAK is not None:
    with open('/tmp/abk.bin','wb') as fh: np.array([NST+1],np.int64).tofile(fh); np.c_[GAK.real,GAK.imag].ravel().tofile(fh)
    env['GBC']='/tmp/abk.bin'
  if os.environ.get('BB') and GB is not None:
    with open('/tmp/abb.bin','wb') as fh: np.array([NST+1],np.int64).tofile(fh); np.c_[GB.real.ravel(),GB.imag.ravel()].ravel().tofile(fh)
    env['BBC']='/tmp/abb.bin'
  r=subprocess.run([EXE,f,out],env=env,capture_output=True,text=True)
  A=np.fromfile('/tmp/abd.bin').reshape(NST,2,nb,NM); return [a[0]+1j*a[1] for a in A], r.stderr
z0=sum(2*np.real(1j*k*S.Om*S.wb[k]) for k in range(1,len(S.wb))) if os.environ.get('ZPHASE') else np.zeros_like(S.X)
if os.environ.get('ZIN'): _zi=np.load(os.environ['ZIN']); z0=_zi['z'].copy()
Q=np.tile(2*psi_ind(z0)/v0p,(NST+1,1)); Q[:,0]=0; t0=time.time(); GB=None
oo_=np.argsort(rq); last_=oo_[-16:]; xl=rq[last_]; al,bl=xl.min(),xl.max(); cl_=(al+bl)/2; hl=(bl-al)/2+1e-9; Vl=np.polynomial.legendre.legvander((xl-cl_)/hl,15)
V1P=np.polynomial.legendre.Legendre(np.linalg.solve(Vl,Bd[0][last_,piv[0]])).deriv()((RO-cl_)/hl)/hl
circ=lambda z: (z*Wf).sum()*S.h**2
G0=float(os.environ.get('GAM0','nan'))   # Gamma(R,0) of the initial data (exact); if nan use -circ(z0)
def kel(z,lost=0.0):   # Kelvin with bookkeeping: Gamma(R,t) = Gamma(R,0) - [circ_strip(t)-circ_strip(0)] - (circulation lost through the strip's outflow)
  g0=G0 if np.isfinite(G0) else -circ(z0); GR=g0-(circ(z)-circ(z0))-lost; return -GR/(2*np.pi*RO*V1P)+0j
GAK=np.full(NST+1,kel(z0)) if os.environ.get('KELVIN') else None
CONV=bool(os.environ.get('CONV')); Uc=0.98; mmC=np.arange(1,NM)[:,None]; xe=S.x[-1]
if CONV:   # 588: far-wake conveyor beyond the strip end (line circulation parcels, advected at Uc)
  if os.environ.get('ZPHASE'):
    exec(open('/home/claude/work/far.py').read().split("res={}")[0].replace("print(","(lambda *a,**k: None)("))
    xs_=np.arange(xe+1.0,3000,2.0); ys_=np.arange(-60,60,0.5); Xf_,Yf_=np.meshgrid(xs_,ys_,indexing='ij'); PX0=xs_.copy(); PG0=dwdt(Xf_,Yf_).sum(1)*0.5*2.0
  else: PX0=np.zeros(0); PG0=np.zeros(0)
  if os.environ.get('ZIN'): PG0=_zi['g'].copy(); PX0=xe+np.arange(len(PG0))*Uc*(H/2)   # fixed conveyor grid, spacing Uc*dt
PD0=np.zeros_like(PG0)
PERX=bool(os.environ.get('PERX')); EMS=None; KH=int(os.environ.get('KH','180')); TP=NST*H
def qhist(t):   # 593: periodic far-wake history: copies of the last-period emission record shifted by k T, k=1..KH
  if EMS is None: return 0
  st,g=EMS[0],EMS[1]; g=g-g.mean()*float(os.environ.get('MF','1'))   # zero net shed circulation (592 Lemma)
  kk=np.arange(1,KH+1); X=xe+Uc*(t-st[:,None]+kk[None,:]*TP)       # (nem, KH)
  Wt=(g[:,None]*np.ones_like(X)).ravel(); Xr=X.ravel()
  out=((RO/Xr[None,:])**mmC/(2*mmC)*Wt[None,:]).sum(1)
  if DIP and len(EMS)>2:   # 615: street dipole, (R/(x+iy))^m ~ (R/x)^m (G - i m D/x)
    Dt=(EMS[2][:,None]*np.ones_like(X)).ravel(); out=out-DIP*1j*((RO/Xr[None,:])**mmC/2*Dt[None,:]/Xr[None,:]).sum(1)
  return np.r_[0,2*out/(2*np.pi)/v0p]
DIP=float(os.environ.get('DIP','0')); TC=bool(os.environ.get('TC'))
def qfar(px,pg,pd=None):
  if not len(px): return 0
  out=((RO/px[None,:])**mmC/(2*mmC)*pg[None,:]).sum(1)
  if DIP and pd is not None: out=out-DIP*1j*((RO/px[None,:])**mmC/2*pd[None,:]/px[None,:]).sum(1)
  return np.r_[0,2*out/(2*np.pi)/v0p]
GRd=lambda y: 2*np.pi*RO*np.real(-np.polynomial.legendre.Legendre(np.linalg.solve(Vl,(Bd[0]@y)[last_,0])).deriv()((RO-cl_)/hl)/hl)
ZST=[None]*(NST+1)
def om0prof(z):   # strip azimuthal-mean vorticity omega_0(r) on the annulus, binned
  ed=np.linspace(RO-float(os.environ.get('DOV','2')),RO,9); rc_=0.5*(ed[1:]+ed[:-1]); v=np.zeros(len(rc_))
  for i in range(len(rc_)):
    sel=(Rs>=ed[i])&(Rs<ed[i+1]); v[i]=(z[sel]).sum()*S.h**2/(np.pi*(ed[i+1]**2-ed[i]**2))
  return lambda r: np.interp(r,rc_,v)
A0=np.full(NST+1,Y0[piv[0],0]+0j); KAP=None; A0p=None; Gp=None; GKt=None
for it in range(NIT+1):
  states,err=run_disc(Q)
  if os.environ.get('M01D') and GKt is not None:   # 586: m=0 edge value psi_0(R) from the 1D velocity solver (forcing: disc m!=0 states; edge: Kelvin)
    if 'M0S_' not in globals():
      from m0lib import M0
      M0S_=M0(f)
    T_=M0S_.run([Y0]+states,np.real(GKt)/(2*np.pi*RO),Y0); A0new=T_[:,piv[0]]
    print('   m0-1D: |dA0| %.3e'%abs(A0new-A0).max(),flush=True); A0=A0new
  if os.environ.get('PSI0K'):
    Gd=np.array([GRd(Y0)]+[GRd(st) for st in states])
    if GKt is not None and os.environ.get('PSI0K')=='2':
      # 581: a(t) = psi_0(R-d) - int_{R-d}^R u_theta dr, u_theta(r) = (Gamma_K - 2pi int_r^R omega_0 r' dr')/(2 pi r)   (lagged disc state, Kelvin Gamma_K)
      dlt=float(os.environ.get('PDEL','3')); A0n=A0.copy()
      for n_,st in enumerate([Y0]+states):
        P0_,P1_,w_=profiles(st); w0=np.real(w_[:,0]); sel=rq>=RO-dlt; rr=rq[sel]; ww=w0[sel]; wt_=wr[sel]
        i0=np.argmin(abs(rq-(RO-dlt))); psi_in=np.real(P0_[i0,0]); r_in=rq[i0]
        rg=np.linspace(r_in,RO,200); om_g=np.interp(rg,rq[o_],w0[o_])
        if os.environ.get('SANN') and ZST[n_] is not None: om_g=np.where(rg>RC,ZST[n_](rg),om_g)   # 582: annulus omega_0 from the strip
        cum=np.r_[0,np.cumsum(0.5*(om_g[1:]*rg[1:]+om_g[:-1]*rg[:-1])*np.diff(rg))]; inner_to_R=cum[-1]-cum
        ut_=(GKt[n_]-2*np.pi*inner_to_R)/(2*np.pi*rg); A0n[n_]=(psi_in-np.trapezoid(ut_,rg))/v0p
      print('   psi0 (identity form) |dA0| %.3e  |A0| %.3e'%(abs(A0n-A0).max(),abs(A0n).max()),flush=True); RLX=float(os.environ.get('RLX','1')); A0=A0+RLX*(A0n-A0); A0[0]=Y0[piv[0],0]
    elif GKt is not None:
      if A0p is None: KAP=float(os.environ.get('KAP0','-0.01'))
      else:
        da=(A0-A0p).real; dg=Gd-Gp; KAP=(da*dg).sum()/max((dg*dg).sum(),1e-30) if (dg*dg).sum()>1e-12 else KAP
      A0p=A0.copy(); Gp=Gd.copy(); A0=A0+KAP*(GKt-Gd); A0[0]=Y0[piv[0],0]
      print('   psi0 update: kappa %.4g  |Gk-Gd| %.3e'%(KAP,np.abs(GKt-Gd).max()),flush=True)
  if it==NIT: break
  for ip_ in range(int(os.environ.get('NPER','1')) if PERX else 1):   # 595: inner strip-only periods with the same disc trajectory
    ZSTn=[None]*(NST+1); GKn=np.zeros(NST+1);
    if GKC: GT0=GRd(Y0)-GamM(z0,ANN)+GamM(z0,OWN)
    GKn[0]=GRd(Y0) if GKC else -circ(z0); lost=0.0; z=z0.copy(); GAKn=np.zeros(NST+1,complex); GAKn[0]=kel(z0) if os.environ.get('KELVIN') else 0; GBn=np.zeros((NST+1,NM),complex); Qn=np.zeros_like(Q); em_t=[]; em_g=[]; em_d=[]; PX,PG=(PX0.copy(),PG0.copy()) if CONV else (None,None); PD=(PD0.copy() if CONV else None); Qn[0]=2*psi_ind(z)/v0p+(qfar(PX,PG,PD) if CONV else 0)+(qhist(0.0) if PERX else 0); dt=H/2
    for n in range(NST):
      def _drive(yv):
        P0,P1,w=profiles(yv); pind=psi_ind(z); zD=eval_pts(w,Rs[inD],Ts[inD]); ur,ut=ext_vel(yv,P1,pind,Ro,To)
        ue=np.zeros_like(S.X); ve=np.zeros_like(S.X); ue[out_]=ur*np.cos(To)-ut*np.sin(To); ve[out_]=ur*np.sin(To)+ut*np.cos(To)
        if DEC:
          oc=Rs>RC; urc,utc=ext_vel_dec(yv,Rs[oc],Ts[oc]); ue=np.zeros_like(S.X); ve=np.zeros_like(S.X); ue[oc]=urc*np.cos(Ts[oc])-utc*np.sin(Ts[oc]); ve[oc]=urc*np.sin(Ts[oc])+utc*np.cos(Ts[oc])
        return zD,ue,ve
      yn=Y0 if n==0 else states[n-1]; DA=_drive(yn)
      DB=_drive(states[n]) if (TC and n<len(states)) else DA   # 617: drive at t=(n+1)H for time-centred coupling
      z[inD]=DA[0]; ue,ve=DA[1],DA[2]
      t=n*H
      for sub in range(2):
        if TC: wB=0.25+0.5*sub; z[inD]=(1-wB)*DA[0]+wB*DB[0]; ue=(1-wB)*DA[1]+wB*DB[1]; ve=(1-wB)*DA[2]+wB*DB[2]
        if CONV: U_c,_=S.vel(t); flc=(U_c[-1]*z[-1]).sum()*S.h*dt; fld=(U_c[-1]*z[-1]*S.Yg[-1]).sum()*S.h*dt; em_t.append(t); em_g.append(flc); em_d.append(fld)
        if GKC: zn=S.step(z,t,dt,uext=(ue,ve)); lost+=S.steplost
        else:
          U_,V_=S.vel(t); lost+=dt*(U_[-1]*z[-1]).sum()*S.h      # circulation flux out through x=x1
          zn=S.step(z,t,dt,uext=(ue,ve))
        zn[inD]=z[inD]; z=zn; t+=dt
        if CONV: PX=np.r_[xe,PX+Uc*dt]; PG=np.r_[flc,PG]; PD=np.r_[fld,PD]
      Qn[n+1]=2*psi_ind(z)/v0p+(qfar(PX,PG,PD) if CONV else 0)+(qhist((n+1)*H) if PERX else 0)
      if os.environ.get('SANN'): ZSTn[n+1]=om0prof(z)
      if GKC: GKn[n+1]=GT0-GamM(z,OWN)-lost+GamM(z,ANN)
      elif os.environ.get('GCONS'):   # 582: Gamma(R) = Gamma_disc(r_c) + strip annulus circulation (r_c < r < R); r_c = RO-DOV
        rc=RO-float(os.environ.get('DOV','2')); ic=np.argmin(abs(rq-rc)); stn=states[n]; P1c=np.real(-(Bd[1]@stn)[ic,0]); Wa=np.clip((Rs-rq[ic])/S.h+0.5,0,1)*(1-Wf)
        GKn[n+1]=2*np.pi*rq[ic]*P1c+(z*Wa).sum()*S.h**2
      else: GKn[n+1]=-circ(z)
      if os.environ.get('KELVIN'): GAKn[n+1]=kel(z,lost)
      if os.environ.get('BB'): GBn[n+1]=gB(z,states[n],yn)
    GBn[0]=GBn[1]; GBn[:,0]=0; GB=GBn if os.environ.get('BB') else None
    GAK=GAKn if os.environ.get('KELVIN') else None
    GKt=GKn; ZST=ZSTn
    if os.environ.get('ZOUT'): np.savez(os.environ['ZOUT'],z=z,g=PG[:int(os.environ.get('NG','20000'))] if CONV else np.zeros(0),g0=PG[0] if CONV else 0)
    if PERX: z0=z.copy(); EMS=(np.array(em_t),np.array(em_g),np.array(em_d))
  Qn[:,0]=0; dq=np.linalg.norm(Qn-Q)/max(np.linalg.norm(Qn),1e-300)
  if os.environ.get('AND') and PERX and EMS is not None:   # 594: Anderson acceleration of the sweep fixed point (Q, A0, z0, emission record, Kelvin series)
    if 'AX' not in globals(): AX=[]; AF=[]
    def _pk(Q_,A_,z_,g_,G_): return np.r_[Q_.real.ravel(),Q_.imag.ravel(),A_.real,A_.imag,z_.ravel(),g_,np.real(G_)]
    xo=_pk(Q,A0prev if 'A0prev' in globals() else A0,z0prev if 'z0prev' in globals() else z0,gprev if 'gprev' in globals() else EMS[1],GKprev if 'GKprev' in globals() else GKt)
    xn=_pk(Qn,A0,z0,EMS[1],GKt); AX.append(xo); AF.append(xn-xo); mA=int(os.environ.get('AND'))
    AX=AX[-mA:]; AF=AF[-mA:]
    if len(AF)>1:
      dF=np.array([AF[i+1]-AF[i] for i in range(len(AF)-1)]).T; dX=np.array([AX[i+1]-AX[i] for i in range(len(AX)-1)]).T
      gam=np.linalg.lstsq(dF,AF[-1],rcond=None)[0]; xa=xn-(dX+dF)@gam
      i0=0; nQ=Q.size
      Qn=(xa[i0:i0+nQ]+1j*xa[i0+nQ:i0+2*nQ]).reshape(Q.shape); i0+=2*nQ
      A0=xa[i0:i0+len(A0)]+1j*xa[i0+len(A0):i0+2*len(A0)]; i0+=2*len(A0)
      z0=xa[i0:i0+z0.size].reshape(z0.shape); i0+=z0.size; gg=xa[i0:i0+len(EMS[1])]; i0+=len(EMS[1]); EMS=(EMS[0],gg); GKt=xa[i0:i0+len(GKt)]
      print('   anderson: depth %d'%len(AF),flush=True)
  A0prev=A0.copy(); z0prev=z0.copy(); gprev=EMS[1].copy() if EMS is not None else None; GKprev=np.real(GKt).copy()
  Q=Qn
  print('sweep %d: |dQ|/|Q| %.2e  |Q| %.3e  strip circ %.4f  %.0fs'%(it,dq,np.linalg.norm(Q),(z*out_).sum()*S.h**2,time.time()-t0),flush=True)
print([l for l in err.splitlines() if '_L2' in l][-1])
