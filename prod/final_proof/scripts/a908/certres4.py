"""908: residual functionals rho_i of the global certificates on the WHOLE exterior 1<r<RM: L x_i + dOm_i d_tau ubar - e_i  against all fields of a spline space that starts at the cylinder and passes freely through the
 overlap 44<r<48.  x_i = curl( Z psi_in + (1-Z) psi_out ), Z a smooth cut-off falling from 1 to 0 on [44.2,47.8]; the cost of the gluing is part of rho_i.
 The angular resolution near the cylinder is lower than in certres2.py; the two checks complement each other.
 usage: certres4.py [i0 i1]      env g6, ORB, BASE; PD=5 NQ=6 RMAX"""
import sys,os;sys.path.insert(0,'../a894');sys.path.insert(0,'.');os.environ['PD']='5';os.environ['NQ']='6'
from common import *
import osg2
from osg2 import *
from outres2 import lowmats
from scipy.linalg import cholesky_banded,cho_solve_banded
from gmode import Modes
CT=np.complex128 if os.environ.get('DBL') else np.complex64;log=lambda *a:print(*a,flush=True);nu=.04;ETA,C0=.3,.002;RM=float(os.environ.get('RM','800'));KT=int(os.environ.get('KT','5'));KX=8;KB=8;CL=np.load(os.environ.get('CERT','/tmp/w908/cert_list.npz'),allow_pickle=True);files=[str(f) for f in CL['files']];n=len(files);be=np.sqrt(CL['beta']);dO=CL['dOm'];XO=CL['X'];HS=float(os.environ.get('HS','1'))
X=[1,1.5,2.5,4,10,20,48,100,200,400,900];Hh=[.12,.14,.25,.4,.6,.8,.9,1.1,1.5,2.4,4.5];r=[1.]
GEOR=float(os.environ.get('GEOR','0'))                                      # steps grow in proportion to r beyond r=900
while r[-1]<RM: r.append(r[-1]+min(float(os.environ.get('HMAX','1e9')) if r[-1]<float(os.environ.get('HR','1e9')) else 1e9,max(HS*np.interp(r[-1],X,Hh),GEOR*r[-1]*min(1,(r[-1]-900)/900) if r[-1]>900 else 0)))
rk=np.array(r);j=abs(rk-48).argmin();rk[j]=48.
if os.environ.get('RKF'): rk=np.load(os.environ['RKF'])['rk'];rk=rk[rk<=RM*1.001]                       # test space on the radial grid of a given file
G=Outer(rk,[len(rk)-1]*(KT+1),nxi=int(os.environ.get('NXI','36')),c0=2.8,Om=.38316,log=log);nq,ns=G.th.shape;G.tx_=G.geo(G.rho,G.xi)[2];R=G.r[:,0];ni=int((R<48).sum());n4=int((R<44).sum());log('grid %d lines x %d, nodes %d x %d'%(G.NR,G.nx,nq,ns))
zz=np.load(os.environ['ORB']);Om=float(zz['Om']);K=16;cb=padK(zz['c'],K)[K:K+KB+1];Cg=gc._core_for(SPEC%K);Mg=Cg.M;mg=np.arange(-Mg,Mg+1);C1=gc._core_for(SPEC0%1);M1=C1.M;m1=np.arange(-M1,M1+1)
def spec(basis,c,mm,rr,base=False):
    """u_r,u_t,om,psi,psi_r Fourier (k,m,q) at radii rr"""
    if not base: c=c.copy();c[int(os.environ.get('KDROP','9')):]=0             # harmonics that the outer solver does not carry are left to gsolve.py altogether
    P=[np.einsum('kmj,qj->kmq',c,np.asarray(basis.eval(rr,d)),optimize=True) for d in range(3)]
    if base:
        M=(len(mm)-1)//2
        for q,b in enumerate((rr-2+1/rr,1-1/rr**2,2/rr**3)): P[q][0,M+1]+=b/2j;P[q][0,M-1]-=b/2j
    im=1j*mm[None,:,None];return im*P[0]/rr,-P[1],-(P[2]+P[1]/rr+im**2*P[0]/rr**2),P[0],P[1]
def tonodes(f,mm,keep,Kn):
    o=np.zeros((4,Kn+1,nq,ns),CT)
    for jj in range(f[0].shape[2]):
        e=np.exp(1j*np.outer(mm[keep],G.th[jj]))
        for a in range(4): o[a,:f[a].shape[0],jj]=f[a][:,keep,jj]@e
    return o
def outer_nodes(rkn,nxb,p,nend,get,Kn,sgn):
    """spline outer solution at the nodes r>44: u_r,u_t,om,psi"""
    o=np.zeros((4,Kn+1,nq,ns),CT);kn=np.log(rkn);tx=np.r_[[0.]*p,np.linspace(0,1,nxb+1),[1.]*p];NX=len(tx)-p-1;nx=NX-2;je=np.r_[-1,np.arange(nx),-1];jo=np.r_[0,np.arange(nx),nx-1]
    rho=G.rho[n4:];g=G.geo(rho,G.xi);rr,th,Tx,txx,t_r,trx,trr=g;t=1/Tx
    for k in range(min(Kn+1,len(nend))):
        nk=int(nend[k]);tt=np.r_[[kn[0]]*p,kn[:nk+1],[kn[nk]]*p];q=get(k,len(tt)-p-1,nx);F=np.zeros((len(tt)-p-1,NX),complex);jj=je if k%2==0 else jo;ok=jj>=0;F[:q.shape[0],ok]=q[:,jj[ok]];S=BSpline(tt,F,p);ins=(rho<=tt[-1])&(rho>=tt[0]-1e-12);D={}
        for d1 in range(3):
            V=np.zeros((len(rho),NX),complex);V[ins]=(S.derivative(d1) if d1 else S)(rho[ins]);Sx=BSpline(tx,V.T,p)
            for d2 in range(3-d1): D[d1,d2]=(Sx.derivative(d2) if d2 else Sx)(G.xi).T
        pt=t*D[0,1];pr=D[1,0]-t_r*pt;om=-(D[2,0]-2*t_r*t*D[1,1]+(1+t_r**2)*t**2*D[0,2]+(-(1+t_r**2)*t**3*txx+(2*t_r*t*trx-trr)*t)*D[0,1])/rr**2
        o[0,k,n4:]=pt/rr;o[1,k,n4:]=-pr/rr;o[2,k,n4:]=om;o[3,k,n4:]=D[0,0]
        if k and nk<len(rkn)-1 and tt[-1]<rho[-1]:                                    # beyond its last knot a harmonic k>=1 of osg2 is the potential flow  sum a_m (R/r)^m
            Re=np.exp(tt[-1]);xq,wq_=np.polynomial.legendre.leggauss(8);e_=np.linspace(0,1,101);xi_=(e_[:-1,None]+.01*(xq+1)/2).ravel();ge=G.geo(np.array([tt[-1]]),xi_);the,wte=ge[1][0],np.tile(wq_*.005,100)*ge[2][0];ve=BSpline(tx,S(np.array([tt[-1]-1e-13]))[0],p)(xi_);mt=np.arange(1,61);tq=(np.sin if k%2==0 else np.cos)(np.outer(mt,the));am=(2/np.pi)*(tq*wte)@ve;a0=0 if k%2==0 else (wte@ve)/np.pi
            for jq in np.where(rho>tt[-1])[0]: f_=am*(Re/rr[jq,0])**mt;m_t=np.outer(mt,th[jq]);sn,cs=np.sin(m_t),np.cos(m_t);o[0,k,n4+jq]=((f_*mt)@(cs if k%2==0 else -sn))/rr[jq,0];o[1,k,n4+jq]=((f_*mt)@(sn if k%2==0 else cs))/rr[jq,0];o[3,k,n4+jq]=a0+f_@(sn if k%2==0 else cs)
        if sgn and k==0: o[0,0,n4:]+=np.cos(th);o[1,0,n4:]-=np.sin(th);o[3,0,n4:]+=rr*np.sin(th)
    return o
RA,RB=44.2,47.8;xz=np.clip((R-RA)/(RB-RA),0,1)[:,None];Z=1-xz**4*(35-84*xz+70*xz**2-20*xz**3);Z1=-140*xz**3*(1-xz)**3/(RB-RA);Z2=-420*xz**2*(1-xz)**2*(1-2*xz)/(RB-RA)**2;ov=slice(n4,ni);wth=G.wx*G.tx_
def glue(a,b):
    """a: interior fields (u_r,u_t,om,psi) for r<48, b: outer fields for r>44.  Returns glued (u_r,u_t,om) and the relative mismatch of the velocities in the overlap"""
    o=np.zeros((3,)+a.shape[1:],CT);o[:,:,:n4]=a[:3,:,:n4];o[:,:,ni:]=b[:3,:,ni:];d=a[:,:,ov]-b[:,:,ov]
    for k in range(1,a.shape[1],2): d[3,k]-=((d[3,k]*wth[ov]).sum(1)/np.pi).mean()                # odd k: the constant of psi is a gauge
    z,z1,z2,ro=Z[ov],Z1[ov],Z2[ov],R[ov][:,None];o[0,:,ov.start:ov.stop]=z*a[0,:,ov]+(1-z)*b[0,:,ov];o[1,:,ov.start:ov.stop]=z*a[1,:,ov]+(1-z)*b[1,:,ov]-z1*d[3];o[2,:,ov.start:ov.stop]=z*a[2,:,ov]+(1-z)*b[2,:,ov]+2*z1*d[1]-(z2+z1/ro)*d[3]
    w=G.dA[ov];nn=lambda f:np.sqrt((w*(abs(f[0])**2+abs(f[1])**2)).sum((1,2)));return o,nn(d)/np.sqrt((nn(a[:,:,ov])**2).sum())
# base flow at the nodes
f=spec(Cg.basis,cb,mg,R[:ni],True);BFi=tonodes(f,mg,abs(mg)<=300,KB);b=np.load('/tmp/w908/base_%s.npz'%os.environ['BASE']);off=[0]
def getb(k,NRk,nx): q=b['c'][off[0]:off[0]+NRk*nx].reshape(NRk,nx);off[0]+=NRk*nx;return q
BFo=outer_nodes(b['rk'],int(b['nxi']),int(b['tpd']),b['nend'],getb,KB,True);U,mb=glue(BFi,BFo);log('base flow: relative mismatch of the velocities in the overlap by harmonic '+' '.join('%.0e'%v for v in mb));PSIb=BFo[3,0].real.copy();del BFi,BFo
nc=CL['nend'];offc=np.r_[0,np.cumsum([])].astype(int);PC=int(CL['PD']);NXc=int(CL['nxi'])+PC;nxc=NXc-2;dims=[(int(e)+PC)*nxc for e in nc];offc=np.r_[0,np.cumsum(dims)];getc=lambda i:(lambda k,NRk,nx:XO[i][offc[k]:offc[k+1]].reshape(NRk,nx))
Md=Modes(os.environ.get('MODES','glob35'))
from scipy.linalg.blas import dsbmv
fac=[];BO={}                                                                       # BO[k] (odd k): the extra test field with net swirl, psi = 1 on the cylinder and 0 at infinity: (H e, H_ee - e'H H^-1 H e, H^-1 H e)
STRONG=int(os.environ.get('STRONG','0'))                                           # STRONG=1: test norm with the transport term of the reserve in (A)  (strongnorm.py)
if STRONG: from strongnorm import Strong,bandmul;SN=Strong(G,PD,NQ)
for k in range(KT+1):
    if STRONG: kl,A_=SN.mat(k)
    else: kl,K_,M_=lowmats(G,k,[k]);A_=2*(ETA*K_+(C0 if k else 0)*M_);del K_,M_
    a=2*G.nx;N_=(G.NRk[k]-2)*G.nx;ab=A_[:,a:N_].copy()
    for q in range(1,kl+1): ab[q,N_-a-q:]=0
    fac.append(cholesky_banded(ab,lower=True,overwrite_ab=True,check_finite=False))
    if k%2:
        e=np.zeros(A_.shape[1]);e[:a]=1.
        if STRONG: h=bandmul(kl,A_,e)
        else: h=dsbmv(kl,1.,np.asfortranarray(A_),e,lower=1)
        hi=h[a:N_];q=cho_solve_banded((fac[k],True),hi,check_finite=False);BO[k]=(q.conj(),(h[:a].sum()-hi.conj()@q).real)
    del A_
CO=[np.load(f) for f in os.environ['CORR'].split(',')] if os.environ.get('CORR') else None                 # spline corrections of gsolve.py (several files, possibly on different grids)
COw=sum(q['w'][:n] for q in CO) if CO is not None else 0
def corr_nodes(i):
    global n4
    sv=n4;n4=0;o=0
    for q in CO:
        c=q['c'][i] if q is not None else 0;KH=int(q['KH']);p=int(q['PD']);nn=len(q['rk'])-1;ks=[k for k in range(KH+1) if abs(c[:,:,max(0,2*k-1):2*k+1]).max()>0];o=o+outer_nodes(q['rk'],int(q['nxi']),p,[nn]*(KH+1),lambda k,NRk,nx:c[:,:,0].astype(complex) if k==0 else (c[:,:,2*k-1]-1j*c[:,:,2*k])/2**.5,KX,False)
    n4=sv
    if np.ndim(o): global PSIc;PSIc=o[3,0].real;o=o[:3]
    return o
def orbit_total(U):
    """909: orbit = glued flow + corrections (CORR), from there the explicit steady wake (WAKE = npz: constants q, order N, blended in on Ra < r < Rb), + corrections made afterwards (CORR2).  Returns fields and change of frequency"""
    global CO,PSIc;PSIc=0.;w=0.
    if CO is not None: U=U+corr_nodes(0);w=float(COw[0])
    if os.environ.get('WAKE'):
        from wakeorb import blend;U=blend(U,PSIb+PSIc,G,np.load(os.environ['WAKE']))
        if os.environ.get('CORR2'): sv=CO;CO=[np.load(f) for f in os.environ['CORR2'].split(',')];U=U+corr_nodes(0);w+=sum(float(q['w'][0]) for q in CO);CO=sv
    return U,w
g=lambda f,k:(f[k] if k>=0 else np.conj(f[-k]));rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(2,G.NR-2)]));ED=[float(v) for v in os.environ.get('EDG','1,3,10,30,44,52,60,100,200,400').split(',')]+[RM];RR=[];SS=[];SW=[]
i0,i1=(int(sys.argv[1]),int(sys.argv[2])) if len(sys.argv)>2 else (0,n)
for i in range(i0,i1):
    t0=time.time()
    if os.environ.get('NOBASE'): x=np.zeros((3,KX+1,nq,ns),CT);mm=np.zeros(6)
    else: z=np.load(files[i]);c=z['c'];Kc=(c.shape[0]-1)//2;kx=min(KX,Kc);c=c[Kc:Kc+kx+1].astype(complex);f=spec(C1.basis,c,m1,R[:ni]);x,mm=glue(tonodes(f,m1,abs(m1)<=140,KX),outer_nodes(CL['rk'],int(CL['nxi']),PC,nc,getc(i),KX,False));
    d=float(dO[i]);
    if CO is not None: x+=corr_nodes(i);d+=float(COw[i])
    rows=[];sw=np.zeros(KT+1,complex)
    for k in range(KT+1):
        fr=np.zeros((nq,ns),complex);ft=fr.copy()
        for l in range(-KB,KB+1):
            h=k-l
            if abs(h)>KX: continue
            fr-=g(U[2],l)*g(x[1],h)+g(x[2],h)*g(U[1],l);ft+=g(U[2],l)*g(x[0],h)+g(x[2],h)*g(U[0],l)
        fr+=1j*k*(Om*x[0,k]+d*U[0,k]);ft+=1j*k*(Om*x[1,k]+d*U[1,k]);w=nu*(x[2,k]-(Md.om(i,k,R,xi=G.xi) if k<=Md.KH else 0));q=G.adj(k,fr*G.dA*2,ft*G.dA*2,w*G.dA*2).ravel();rows.append(q[2*G.nx:(G.NRk[k]-2)*G.nx])
        if k%2: sw[k]=(q[:2*G.nx].sum()-BO[k][0]@rows[k])/BO[k][1]**.5
    so=[cho_solve_banded((fac[k],True),q,check_finite=False) for k,q in enumerate(rows)];e=[(q.conj()*s).real*(1 if k==0 else 2) for k,(q,s) in enumerate(zip(rows,so))];pr=sum(a.reshape(-1,G.nx).sum(1) for a in e);RR.append(rows);SS.append(so);SW.append(sw)
    log('x_%02d: mismatch by harmonic %s ; |rho|_* = %.4f ; by harmonic '%(i,' '.join('%.0e'%v for v in mm[:6]),sum(a.sum() for a in e)**.5)+' '.join('%.3f'%max(a.sum(),0)**.5 for a in e)+' ; by r '+' '.join('%g:%.3f'%(p,max(pr[(rl>=p)&(rl<q)].sum(),0)**.5) for p,q in zip(ED,ED[1:]))+' ; swirl %.4f (%.0fs)'%(np.linalg.norm(sw)*2**.5,time.time()-t0))
Gm=np.array([[sum((1 if k==0 else 2)*np.vdot(a[k],s[k]).real for k in range(KT+1)) for s in SS] for a in RR]);SW=np.array(SW);Gm=Gm+2*(SW.conj()@SW.T).real;b_=be[i0:i1];print('R^2 on the whole exterior: %.4f'%np.linalg.eigvalsh(Gm*b_[:,None]*b_)[-1]);np.savez(os.environ.get('GRAM','/tmp/w908/gram_rho.npz'),G=Gm,beta=be**2)
# size of the functionals themselves:  E^2 = max |sum c_i beta_i^(1/2) e_i|^2_{Z'},  |c|=1
if i1-i0==n:
    Q=[];Z_=[]
    for i in range(n): q=[G.adj(k,0*G.dA,0*G.dA,nu*Md.om(i,k,R,xi=G.xi)*G.dA*2).ravel()[2*G.nx:(G.NRk[k]-2)*G.nx] for k in range(min(KT,Md.KH)+1)];Q.append(q);Z_.append([cho_solve_banded((fac[k],True),v,check_finite=False) for k,v in enumerate(q)])
    Ge=np.array([[sum((1 if k==0 else 2)*np.vdot(a[k],s[k]).real for k in range(len(a))) for s in Z_] for a in Q]);print('E = %.2f ; |e_i|_* '%np.linalg.eigvalsh(Ge*be[:,None]*be)[-1]**.5+' '.join('%.2f'%v for v in np.sqrt(np.diag(Ge))))
