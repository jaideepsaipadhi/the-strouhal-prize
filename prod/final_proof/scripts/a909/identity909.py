"""909: independent check of the pointwise form (form.py).  Left side: <L* z, J z> - reserves, computed directly from the definition by spectral differentiation in Cartesian components.
 Right side: integral of u^T C(x) u.  Base flow and test field: random analytic fields of the symmetry class (base at rest on the wall; psi = psi_r = 0 on the wall [plus a net-swirl part], compact support)."""
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,form
from form import *
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0);RR=4.;Nr,Nt,Nq=56,96,40
j=np.arange(Nr+1);x=np.cos(np.pi*j/Nr);c=np.r_[2,np.ones(Nr-1),2]*(-1.)**j;X=np.tile(x,(Nr+1,1)).T;D=np.outer(c,1/c)/(X-X.T+np.eye(Nr+1));D-=np.diag(D.sum(1));r=1+(RR-1)*(x+1)/2;Dr=D*2/(RR-1)
wc=np.zeros(Nr+1);th_=np.pi*j/Nr;v=np.ones(Nr-1);wc[0]=wc[-1]=1/(Nr**2-1.)                       # Clenshaw-Curtis
for k in range(1,Nr//2): v-=2*np.cos(2*k*th_[1:-1])/(4*k*k-1)
v-=np.cos(Nr*th_[1:-1])/(Nr**2-1);wc[1:-1]=2*v/Nr;w=wc*(RR-1)/2
th=2*np.pi*np.arange(Nt)/Nt;tau=2*np.pi*np.arange(Nq)/Nq;R=r[:,None,None];TH=th[None,:,None];co,si=np.cos(TH),np.sin(TH)
def fd(a,ax,L=2*np.pi): n=a.shape[ax];k=np.fft.fftfreq(n,1/n);k[n//2]=0;s=[1]*a.ndim;s[ax]=n;return np.fft.ifft(1j*k.reshape(s)*np.fft.fft(a,axis=ax),axis=ax).real
dr=lambda a:np.tensordot(Dr,a,(1,0));dth=lambda a:fd(a,1);dt=lambda a:Om*fd(a,2);dx=lambda a:co*dr(a)-si/R*dth(a);dy=lambda a:si*dr(a)+co/R*dth(a)
def rand(Km,Mm,rad):
    o=np.zeros((Nr+1,Nt,Nq))
    for k in range(Km+1):
        for q in ((0,) if k==0 else (0,1)):
            tf=np.cos(k*tau) if q==0 else np.sin(k*tau);ang=sum(rng.normal()*(np.sin(m*th) if k%2==0 else np.cos(m*th)) for m in range(0 if k%2 else 1,Mm+1));o+=rad(rng)[:,None,None]*ang[None,:,None]*tf[None,None]
    return o
Psi=rand(2,3,lambda g:(r-1)**2*np.polyval(g.normal(size=3)*[.02,.1,.3],r-1)*.5);KZ=3
psi=rand(KZ,3,lambda g:(r-1)**2*(RR-r)**4*np.polyval(g.normal(size=3),(r-2)))*.02
sw=np.where(r<RR,((RR-r)/(RR-1))**4*(1+4*(r-1)/(RR-1)),0);assert abs((Dr@sw)[-1])<1e-9;psi=psi+(.3*np.cos(tau)-.2*np.sin(3*tau))[None,None]*sw[:,None,None]        # net swirl: psi = c(t) on the wall, psi_r = 0 there
U,V=dy(Psi),-dx(Psi);z=np.array([dy(psi),-dx(psi)]);KM=KZ+4+KB if False else 12;m=Modes(KM)
def tmul(a,f):                                   # apply the real matrix f (N x N, acting on time coefficients) to a field
    B0=np.ones((m.N,Nq))
    for k in range(1,KM+1): B0[2*k-1],B0[2*k]=2**.5*np.cos(k*tau),2**.5*np.sin(k*tau)
    return ((a@B0.T/Nq)@f.T)@B0
Tm=np.diag(m.tau);Tz=lambda a:tmul(a,Tm);ev=eps(np.broadcast_to(r[:,None],(Nr+1,Nt)).ravel(),np.broadcast_to(th[None],(Nr+1,Nt)).ravel());e=ev[0].reshape(Nr+1,Nt,1)
Dt=lambda a:dt(a)+U*dx(a)+V*dy(a);lap=lambda a:dx(dx(a))+dy(dy(a))
Ls=np.array([-Dt(z[i])+(dx(U)*z[0]+dx(V)*z[1] if i==0 else dy(U)*z[0]+dy(V)*z[1])-nu*lap(z[i]) for i in (0,1)])
chi=e*Dt(Tz(psi));J=np.array([z[0]+GAM*tmul(z[0],m.H)-Tz(dy(chi)),z[1]+GAM*tmul(z[1],m.H)+Tz(dx(chi))]);P0=np.diag((m.k==0)*1.);e2=eps2(np.broadcast_to(r[:,None],(Nr+1,Nt)).ravel(),np.broadcast_to(th[None],(Nr+1,Nt)).ravel())[0].reshape(Nr+1,Nt,1);chi=e2*Dt(tmul(psi,P0));J+=np.array([-tmul(dy(chi),P0),tmul(dx(chi),P0)]);print('J z on the wall: %.1e (size of J z %.1e)'%(abs(J[:,-1]).max(),abs(J).max()))
mean=lambda a:(a*w[:,None,None]*R).sum()*2*np.pi/Nt/Nq
zT=np.array([Tz(z[0]),Tz(z[1])]);Sxx,Sxy=dx(U),.5*(dy(U)+dx(V));g=[Dt(zT[0])-(Sxx*zT[0]+Sxy*zT[1]),Dt(zT[1])-(Sxy*zT[0]-Sxx*zT[1])];osc=[a-a.mean(2,keepdims=True) for a in z]
lhs=mean(Ls[0]*J[0]+Ls[1]*J[1]);R1=(lambda ps,e,g:DEL*mean(e*(dx(Dt(ps))**2+dy(Dt(ps))**2)) if form.RESL else DEL*mean(e*(g[0]**2+g[1]**2)));res=ETA*nu*mean(sum(d(a)**2 for d in (dx,dy) for a in z))+C0*mean(osc[0]**2+osc[1]**2)+R1(Tz(psi),e,g)
zT=np.array([tmul(z[0],P0),tmul(z[1],P0)]);g=[Dt(zT[0])-(Sxx*zT[0]+Sxy*zT[1]),Dt(zT[1])-(Sxy*zT[0]-Sxx*zT[1])];res+=R1(tmul(psi,P0),e2,g)
# right side
F=[Psi_ for Psi_ in ()];Pr=dr(Psi);Pt=dth(Psi)/R;W=-(dr(Pr)+dth(Pt)/R+Pr/R);flds=[Pr,Pt,dr(Pr),dr(Pt),dth(Pt)/R+Pr/R,dr(W),dth(W)/R];B=np.array([np.fft.fft(f,axis=2)[:,:,:KB+1]/Nq for f in flds]).transpose(0,3,1,2)
B0=np.ones((m.N,Nq))
for k in range(1,KM+1): B0[2*k-1],B0[2*k]=2**.5*np.cos(k*tau),2**.5*np.sin(k*tau)
rho=lambda a:R*dr(a);u=np.array([rho(rho(psi)),rho(dth(psi)),dth(dth(psi)),rho(psi),dth(psi),psi])@B0.T/Nq                 # (6, r, th, N)
tot=0
for i in range(Nr+1): C=cform(m,np.full(Nt,r[i]),th,B[:,:,i]);q=np.einsum('fna,nfagb,gnb->n',u[:,i],C,u[:,i],optimize=True);tot+=w[i]/r[i]*q.sum()*2*np.pi/Nt
print('<L*z,Jz> = %.10g , reserves %.6g , difference %.10g ; integral of the pointwise form %.10g ; relative error %.1e'%(lhs,res,lhs-res,tot,abs(lhs-res-tot)/abs(lhs)))

# J z as a pointwise linear map
e_=0;s_=0
for i in range(0,Nr+1,5):
    _,CH=cform(m,np.full(Nt,r[i]),th,B[:,:,i],maps='J');q=np.einsum('fnb,nafb->na',u[:,i],CH[0],optimize=True),np.einsum('fnb,nafb->na',u[:,i],CH[1],optimize=True)          # chi_rho, chi_theta
    Jr=(co*J[0]+si*J[1])[i]*r[i];Jt=(-si*J[0]+co*J[1])[i]*r[i];e_=max(e_,abs(Jr@B0.T/Nq-q[1]).max(),abs(Jt@B0.T/Nq+q[0]).max());s_=max(s_,abs(Jr).max())
print('J z from the pointwise maps: largest error %.1e (size %.1e)'%(e_,s_))
