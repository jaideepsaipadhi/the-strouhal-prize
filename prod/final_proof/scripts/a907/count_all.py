"""907: energy modes per unit length, all harmonics, from x=2 to x=300, frozen-x strips with the real mean profile and the real street bounds q(y)>=|u~|, st(y)>=|S~|.
 n1: plain J with the time-Hilbert term kappa_k (906).   n2: J = 1 + i g(k Om + D_x), |g|<=gm, including the street's cost |g|(q|grad u||u| + st|u|^2).  k=0: also the multiplier phi/U1 is NOT used here."""
import sys;sys.path.insert(0,'.')
import wfield as wf,numpy as np,scipy.linalg as sl
from scipy.interpolate import PchipInterpolator as PI
nu,Om=.04,.383160401;eta=float(sys.argv[1]);gm=float(sys.argv[2]);TH=.3
D=np.load('/tmp/w907/lines.npz');ST={}
for k in D.files:
    y,U,Uy,U2,S0,q,st=D[k];ST[float(k)]=(y,U,q,st)
Wv=[wf.wave(k) for k in range(1,7)];sh=wf.sh
def sym(i):                                                # outer stations, y>=0 half
    y=wf.Y[i];j=np.argsort(y);j=j[y[j]>=0];q=0*y;st=0*y;ka=wf.sh_k1.reshape(wf.ns,wf.ne)[i]
    for k,(a,b,p) in enumerate(Wv[:3],1):
        ay=sh(wf.Dy@a.ravel())[i];by=sh(wf.Dy@b.ravel())[i];ax=1j*k*ka*a[i];bx=1j*k*ka*b[i]                 # x-derivative: wave phase only
        q+=2*np.sqrt(abs(a[i])**2+abs(b[i])**2);st+=2*np.sqrt(abs(ax)**2+abs(.5*(ay+bx))**2)
    return y[j],wf.U1[i][j],q[j],st[j]
for x0 in (56,83,114,156,215,295):
    i=np.argmin(abs(np.where(np.isfinite(wf.X),wf.X,1e99)-x0));y,U,q,st=sym(i)
    if x0==295: q,st=q*0+.0065,st*0+.0022                   # outer data are noisy there; decay law from x=215
    ST[float(wf.X[i])]=(y,U,q,st)
def mats(pr,a,par,N=64,ymax=None):
    y0,U0,q0,s0=pr;w=1.5;Yc=y0.max();Ymax=max(3*Yc,40.);w=max(.35,Yc/14)
    fU=PI(np.r_[y0,Yc*1.5,Ymax*1.01],np.r_[U0,1.,1.]) ;fq=PI(np.r_[y0,Yc*1.5,Ymax*1.01],np.r_[q0,0,0]);fs=PI(np.r_[y0,Yc*1.5,Ymax*1.01],np.r_[s0,0,0]);dU=fU.derivative()
    yl=y0[0] if y0[0]>1e-9 else 0.;yg=yl+w*np.sinh(np.arcsinh((Ymax-yl)/w)*np.linspace(0,1,N+1));g,gw=np.polynomial.legendre.leggauss(4);n=2*N+2;Z=lambda:np.zeros((n,n));V,E,R,Cc,Es,Eq,Vq=Z(),Z(),Z(),Z(),Z(),Z(),Z()
    for i in range(N):
        h=yg[i+1]-yg[i];s=(g+1)/2;y=yg[i]+h*s;W=gw*h/2;I=np.arange(2*i,2*i+4);ix=np.ix_(I,I)
        H=np.array([1-3*s**2+2*s**3,h*(s-2*s**2+s**3),3*s**2-2*s**3,h*(s**3-s**2)]);H1=np.array([-6*s+6*s**2,h*(1-4*s+3*s**2),6*s-6*s**2,h*(3*s**2-2*s)])/h;H2=np.array([-6+12*s,h*(-4+6*s),6-12*s,h*(6*s-2)])/h**2
        u,q,st,up=fU(y),fq(y),fs(y),dU(y);e=lambda c:(H1*W*c)@H1.T+a*a*(H*W*c)@H.T
        V[ix]+=(H2*W)@H2.T+2*a*a*(H1*W)@H1.T+a**4*(H*W)@H.T;E[ix]+=e(1.);Es[ix]+=e(st);Eq[ix]+=e(q);Vq[ix]+=(H2*W*q)@H2.T+2*a*a*(H1*W*q)@H1.T+a**4*(H*W*q)@H.T
        T=(H*W*up)@H1.T;R[ix]+=a*e(u)-.5*a*(T+T.T);Cc[ix]+=a*T              # (a/2) int U''|phi|^2 = -a Re int U' phi phi'
    lo=(0,1) if yl>0 else ((0,) if par=='odd' else (1,));keep=[j for j in range(n) if j not in lo+(n-2,n-1)];k=np.ix_(keep,keep);S=(Cc[k]-Cc[k].T)/2j
    D_=1/np.sqrt(np.diag(V)[keep]);z=lambda A:A*D_[:,None]*D_;return [z(A) for A in (V[k],E[k],R[k],S,Es[k],Eq[k],Vq[k])]
def cnt(Q,V): return int((sl.eigh((Q+Q.conj().T)/2,V,eigvals_only=True,subset_by_index=[0,9])<0).sum())
def run(k):
    par='even' if k%2 else 'odd';xs=sorted(ST);r1=[];r2=[]
    for x in xs:
        pr=ST[x];am=min(3.2,14/max(x,4)**.55+.15);al=np.unique(np.concatenate([np.linspace(-am,am,41)+1e-4,-k*Om*np.linspace(.85,1.9,9)-1e-4 if k else []]));n1=[];n2=[]
        ka=TH*nu*(k*Om)**2/1.05**2
        for a in al:
            V,E,R0,S,Es,Eq,Vq=mats(pr,a,par);R=k*Om*E+R0;P=(1-eta)*nu*V+S-Es;c1=cnt(P-TH*nu*V+ka*E if k else P,V);n1.append(c1);b=cnt(P,V) ;b=min(b,c1)
            if b:
                for g in [s*f*gm for f in (.15,.35,.65,1.) for s in (1,-1)]:
                    for lam in (.5/np.sqrt(a*a+.05),2/np.sqrt(a*a+.05)):
                        b=min(b,cnt(P+g*R-abs(g)*(Es+.5*lam*Vq+.5/lam*Eq),V))
                        if b==0: break
                    if b==0: break
            n2.append(b)
        r1.append(np.trapezoid(n1,al)/2/np.pi);r2.append(np.trapezoid(n2,al)/2/np.pi)
    f=.5 if k==0 else 1.                                      # k=0 is a real field: a and -a are the same mode pair -> half as many complex modes
    r1,r2=f*np.array(r1),f*np.array(r2);xs=np.array(xs);I=lambda r,lo,hi:np.trapezoid(np.interp(np.linspace(lo,hi,400),xs,r),np.linspace(lo,hi,400))
    return xs,r1,r2,[I(r,lo,hi) for r in (r1,r2) for lo,hi in ((1.5,10),(10,48),(48,295))]
if __name__=='__main__':
    ks=[int(s) for s in sys.argv[3].split(',')]
    print('eta %.2f gmax %.2f ; complex modes in x-ranges (1.5,10) (10,48) (48,295):  plain | characteristic'%(eta,gm))
    for k in ks:
        xs,r1,r2,I=run(k);print('k=%2d: plain %5.1f %5.1f %5.1f | char %5.1f %5.1f %5.1f   density char: '%((k,)+tuple(I))+' '.join('%g:%.2f'%(round(a),b) for a,b in zip(xs,r2)),flush=True)
