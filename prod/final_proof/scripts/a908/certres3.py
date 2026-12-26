"""908: residual functionals rho_i of the global certificates on the WHOLE exterior 1<r<RM: L x_i + dOm_i d_tau ubar - e_i  against all fields of a spline space that starts at the cylinder and passes freely through r=48,
 so the interface at r=48 and the outer part are included.  Velocity jumps of x_i at r=48 are first removed by local lifts (their cost is part of rho_i).
 The angular resolution near the cylinder is lower than in certres2.py; the two checks complement each other.
 usage: certres3.py [i0 i1]      env g6, ORB, BASE; PD=5 NQ=6 RMAX"""
import sys,os;sys.path.insert(0,'../a894');sys.path.insert(0,'.');os.environ['PD']='5';os.environ['NQ']='6'
from common import *
import osg2
from osg2 import *
from outres2 import lowmats
from scipy.linalg import cholesky_banded,cho_solve_banded
from gmode import Modes
import osg as osg1
log=lambda *a:print(*a,flush=True);nu=.04;ETA,C0=.3,.002;RM=float(os.environ.get('RM','800'));KT=int(os.environ.get('KT','5'));KX=8;KB=8;CL=np.load(os.environ.get('CERT','/tmp/w908/cert_list.npz'),allow_pickle=True);files=[str(f) for f in CL['files']];n=len(files);be=np.sqrt(CL['beta']);dO=CL['dOm'];XO=CL['X'];HS=float(os.environ.get('HS','1'))
X=[1,1.5,2.5,4,10,20,48,100,200,400,900];Hh=[.12,.14,.25,.4,.6,.8,.9,1.1,1.5,2.4,4.5];r=[1.]
while r[-1]<RM: r.append(r[-1]+HS*np.interp(r[-1],X,Hh))
rk=np.array(r);j=abs(rk-48).argmin();rk[j]=48.;G=Outer(rk,[len(rk)-1]*(KT+1),nxi=int(os.environ.get('NXI','36')),c0=2.8,Om=.38316,log=log);nq,ns=G.th.shape;R=G.r[:,0];ni=int((R<48).sum());log('grid %d lines x %d, nodes %d x %d'%(G.NR,G.nx,nq,ns))
zz=np.load(os.environ['ORB']);Om=float(zz['Om']);K=16;cb=padK(zz['c'],K)[K:K+KB+1];Cg=gc._core_for(SPEC%K);Mg=Cg.M;mg=np.arange(-Mg,Mg+1);C1=gc._core_for(SPEC0%1);M1=C1.M;m1=np.arange(-M1,M1+1)
def spec(basis,c,mm,rr,base=False):
    """u_r,u_t,om,psi,psi_r Fourier (k,m,q) at radii rr"""
    P=[np.einsum('kmj,qj->kmq',c,np.asarray(basis.eval(rr,d)),optimize=True) for d in range(3)]
    if base:
        M=(len(mm)-1)//2
        for q,b in enumerate((rr-2+1/rr,1-1/rr**2,2/rr**3)): P[q][0,M+1]+=b/2j;P[q][0,M-1]-=b/2j
    im=1j*mm[None,:,None];return im*P[0]/rr,-P[1],-(P[2]+P[1]/rr+im**2*P[0]/rr**2),P[0],P[1]
def tonodes(f,mm,keep,Kn):
    o=np.zeros((3,Kn+1,nq,ns),np.complex64)
    for jj in range(f[0].shape[2]):
        e=np.exp(1j*np.outer(mm[keep],G.th[jj]))
        for a in range(3): o[a,:f[a].shape[0],jj]=f[a][:,keep,jj]@e
    return o
def outer_nodes(rkn,nxb,p,nend,get,Kn,sgn):
    """spline outer solution at the nodes r>48 and its trace (psi,psi_r at fixed theta) at r=48 on the angular nodes"""
    o=np.zeros((3,Kn+1,nq,ns),np.complex64);tr=np.zeros((2,Kn+1,ns),complex);kn=np.log(rkn);tx=np.r_[[0.]*p,np.linspace(0,1,nxb+1),[1.]*p];NX=len(tx)-p-1;nx=NX-2;je=np.r_[-1,np.arange(nx),-1];jo=np.r_[0,np.arange(nx),nx-1]
    rho=np.r_[np.log(48.),G.rho[ni:]];g=G.geo(rho,G.xi);rr,th,Tx,txx,t_r,trx,trr=g;t=1/Tx
    for k in range(min(Kn+1,len(nend))):
        nk=int(nend[k]);tt=np.r_[[kn[0]]*p,kn[:nk+1],[kn[nk]]*p];q=get(k,len(tt)-p-1,nx);F=np.zeros((len(tt)-p-1,NX),complex);jj=je if k%2==0 else jo;ok=jj>=0;F[:q.shape[0],ok]=q[:,jj[ok]];S=BSpline(tt,F,p);ins=rho<=tt[-1];D={}
        for d1 in range(3):
            V=np.zeros((len(rho),NX),complex);V[ins]=(S.derivative(d1) if d1 else S)(rho[ins]);Sx=BSpline(tx,V.T,p)
            for d2 in range(3-d1): D[d1,d2]=(Sx.derivative(d2) if d2 else Sx)(G.xi).T
        pt=t*D[0,1];pr=D[1,0]-t_r*pt;om=-(D[2,0]-2*t_r*t*D[1,1]+(1+t_r**2)*t**2*D[0,2]+(-(1+t_r**2)*t**3*txx+(2*t_r*t*trx-trr)*t)*D[0,1])/rr**2
        o[0,k,ni:]=(pt/rr)[1:];o[1,k,ni:]=-(pr/rr)[1:];o[2,k,ni:]=om[1:];tr[0,k]=D[0,0][0];tr[1,k]=pr[0]/48.
        if sgn and k==0: o[0,0,ni:]+=np.cos(th[1:]);o[1,0,ni:]-=np.sin(th[1:]);tr[0,0]+=48*np.sin(th[0]);tr[1,0]+=np.sin(th[0])
    return o,tr,th[0],Tx[0]
ML=64;ml=np.arange(-ML,ML+1)
def lift(P,Pr,mm,tr,th0,Tx0,Kn):
    """fields for r>48 that carry the jumps (psi,psi_r)_in - out, |m|<=ML"""
    kk=abs(mm)<=ML;w=G.wx*Tx0;o=np.zeros((3,Kn+1,nq,ns),np.complex64);J=[]
    for f,t in ((P,tr[0]),(Pr,tr[1])):
        q=np.zeros((Kn+1,2*ML+1),complex);q[:f.shape[0]]=f[:Kn+1,kk]
        for k in range(Kn+1):
            sg=-1 if k%2==0 else 1;E=np.exp(-1j*np.outer(ml,th0));q[k]-=((E*w)@t[k]+sg*(np.conj(E)*w)@t[k])/(2*np.pi)
        J.append(q)
    J[0][:,ML]=0                                                                  # a constant is only a gauge
    wd=np.minimum(4.,60./np.maximum(abs(ml),1));rs=R[ni:];I=np.where(rs<52)[0];x=(rs[I][:,None]-48)/wd;on=(x<1);L0=on*(1-10*x**3+15*x**4-6*x**5);L0p=on*(-30*x**2+60*x**3-30*x**4)/wd;L0q=on*(-60*x+180*x**2-120*x**3)/wd**2;L1=on*wd*(x-6*x**3+8*x**4-3*x**5);L1p=on*(1-18*x**2+32*x**3-15*x**4);L1q=on*(-36*x+96*x**2-60*x**3)/wd
    for a,i in enumerate(I):
        e=np.exp(1j*np.outer(ml,G.th[ni+i]));rr=rs[i];p=J[0]*L0[a]+J[1]*L1[a];pr=J[0]*L0p[a]+J[1]*L1p[a];pq=J[0]*L0q[a]+J[1]*L1q[a];o[0,:,ni+i]=(1j*ml*p/rr)@e;o[1,:,ni+i]=-pr@e;o[2,:,ni+i]=-(pq+pr/rr-ml**2*p/rr**2)@e
    return o,J
# base flow at the nodes
f=spec(Cg.basis,cb,mg,R[:ni],True);BFi=tonodes(f,mg,abs(mg)<=200,KB);b=np.load('/tmp/w908/base_%s.npz'%os.environ['BASE']);off=[0]
def getb(k,NRk,nx): q=b['c'][off[0]:off[0]+NRk*nx].reshape(NRk,nx);off[0]+=NRk*nx;return q
BFo,trb,th0,Tx0=outer_nodes(b['rk'],int(b['nxi']),int(b['tpd']),b['nend'],getb,KB,True);U=BFi+BFo;del BFi,BFo
def own(x): return x
ba=np.load('/tmp/w908/base_a.npz');Ga=osg1.Outer(ba['rk'],[int(x) for x in ba['nend']],nxi=int(ba['nxi']),c0=float(ba['c0']),Om=float(ba['Om']),log=lambda *a:0);Md=Modes(os.environ.get('MODES','glob35'))
from scipy.linalg.blas import dsbmv
fac=[];BO={}                                                                       # BO[k] (odd k): the extra test field with net swirl, psi = 1 on the cylinder and 0 at infinity: (H e, H_ee - e'H H^-1 H e, H^-1 H e)
for k in range(KT+1):
    kl,K_,M_=lowmats(G,k,[k]);a=2*G.nx;N_=(G.NRk[k]-2)*G.nx;ab=(2*(ETA*K_+(C0 if k else 0)*M_))[:,a:N_].copy()
    for q in range(1,kl+1): ab[q,N_-a-q:]=0
    fac.append(cholesky_banded(ab,lower=True,overwrite_ab=True,check_finite=False))
    if k%2: e=np.zeros(K_.shape[1]);e[:a]=1.;h=dsbmv(kl,2.,np.asfortranarray(ETA*K_+C0*M_),e,lower=1);hi=h[a:N_];q=cho_solve_banded((fac[k],True),hi,check_finite=False);BO[k]=(q,h[:a].sum()-hi@q)
g=lambda f,k:(f[k] if k>=0 else np.conj(f[-k]));rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(2,G.NR-2)]));ED=[1,3,10,30,44,52,60,100,200,400,RM];RR=[];SS=[];SW=[]
i0,i1=(int(sys.argv[1]),int(sys.argv[2])) if len(sys.argv)>2 else (0,n)
for i in range(i0,i1):
    t0=time.time();z=np.load(files[i]);c=z['c'];Kc=(c.shape[0]-1)//2;kx=min(KX,Kc);c=c[Kc:Kc+kx+1].astype(complex);f=spec(C1.basis,c,m1,np.r_[R[:ni],48.]);x=tonodes([a[:,:,:ni] for a in f[:3]],m1,abs(m1)<=140,KX)
    xo,tr,_,_=outer_nodes(ba['rk'],int(ba['nxi']),5,ba['nend'],lambda k,NRk,nx:Ga.get(XO[i],k),KX,False);lf,J=lift(f[3][:,:,-1],f[4][:,:,-1],m1,tr,th0,Tx0,KX);x+=xo+lf;ju=np.sqrt(sum((abs(ml*q)**2).sum() for q in J[:1])/48**2+(abs(J[1])**2).sum());ref=np.sqrt((abs(f[0][:,:,-1])**2).sum()+(abs(f[1][:,:,-1])**2).sum());d=float(dO[i]);rows=[];sw=np.zeros(KT+1,complex)
    for k in range(KT+1):
        fr=np.zeros((nq,ns),complex);ft=fr.copy()
        for l in range(-KB,KB+1):
            h=k-l
            if abs(h)>KX: continue
            fr-=g(U[2],l)*g(x[1],h)+g(x[2],h)*g(U[1],l);ft+=g(U[2],l)*g(x[0],h)+g(x[2],h)*g(U[0],l)
        fr+=1j*k*(Om*x[0,k]+d*U[0,k]);ft+=1j*k*(Om*x[1,k]+d*U[1,k]);w=nu*(x[2,k]-(Md.om(i,k,R,xi=G.xi) if k<=Md.KH else 0));q=G.adj(k,fr*G.dA*2,ft*G.dA*2,w*G.dA*2).ravel();rows.append(q[2*G.nx:(G.NRk[k]-2)*G.nx])
        if k%2: sw[k]=(q[:2*G.nx].sum()-BO[k][0]@rows[k])/BO[k][1]**.5
    so=[cho_solve_banded((fac[k],True),q,check_finite=False) for k,q in enumerate(rows)];e=[(q.conj()*s).real*(1 if k==0 else 2) for k,(q,s) in enumerate(zip(rows,so))];pr=sum(a.reshape(-1,G.nx).sum(1) for a in e);RR.append(rows);SS.append(so);SW.append(sw)
    jk=np.sqrt(((abs(ml*J[0])/48)**2+abs(J[1])**2).sum(1))/ref;log('   jump by harmonic '+' '.join('%.1e'%v for v in jk)+' ; velocity at 48 by harmonic '+' '.join('%.1e'%v for v in np.sqrt((abs(f[0][:,:,-1])**2+abs(f[1][:,:,-1])**2).sum(1))/ref));log('x_%02d: relative velocity jump at 48 %.1e ; |rho|_* = %.4f ; by harmonic '%(i,ju/ref,sum(a.sum() for a in e)**.5)+' '.join('%.3f'%max(a.sum(),0)**.5 for a in e)+' ; by r '+' '.join('%g:%.3f'%(p,max(pr[(rl>=p)&(rl<q)].sum(),0)**.5) for p,q in zip(ED,ED[1:]))+' ; swirl %.4f (%.0fs)'%(np.linalg.norm(sw)*2**.5,time.time()-t0))
Gm=np.array([[sum((1 if k==0 else 2)*np.vdot(a[k],s[k]).real for k in range(KT+1)) for s in SS] for a in RR]);SW=np.array(SW);Gm=Gm+2*(SW.conj()@SW.T).real;b_=be[i0:i1];print('R^2 on the whole exterior: %.4f'%np.linalg.eigvalsh(Gm*b_[:,None]*b_)[-1])
# size of the functionals themselves:  E^2 = max |sum c_i beta_i^(1/2) e_i|^2_{Z'},  |c|=1
if i1-i0==n:
    Q=[];Z_=[]
    for i in range(n): q=[G.adj(k,0*G.dA,0*G.dA,nu*Md.om(i,k,R,xi=G.xi)*G.dA*2).ravel()[2*G.nx:(G.NRk[k]-2)*G.nx] for k in range(min(KT,Md.KH)+1)];Q.append(q);Z_.append([cho_solve_banded((fac[k],True),v,check_finite=False) for k,v in enumerate(q)])
    Ge=np.array([[sum((1 if k==0 else 2)*np.vdot(a[k],s[k]).real for k in range(len(a))) for s in Z_] for a in Q]);print('E = %.2f ; |e_i|_* '%np.linalg.eigvalsh(Ge*be[:,None]*be)[-1]**.5+' '.join('%.2f'%v for v in np.sqrt(np.diag(Ge))))
