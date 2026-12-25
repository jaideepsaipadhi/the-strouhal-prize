"""907: coupled count.  Frozen station x: U(t,x,y) = sum_l U_l(y) e^{il(Om t - kap x)} (div-free, |l|<=LS), u = sum_k perp grad(phi_k(y) e^{i(k Om t + (a0 - k kap) x)}).
 G = g(D_x + (kap/Om) D_t) is the number g(a0) on the block a0, so it commutes with the street exactly.  With J = 1 + i g(a0):  Re<Lu,Ju> = P + g R, P=Re<Lu,u>, R=Im<Lu,u>.
 n(a0) = min over |g|<=gm of #neg eigenvalues of P + gR - eta nu|grad u|^2 - c0 sum_{k!=0}|u_k|^2.   Real functionals per unit length = int da0/2pi n(a0)."""
import numpy as np,scipy.linalg as sl,sys
from scipy.interpolate import CubicSpline as CS
nu,Om=.04,.383160401;D=np.load('/tmp/w907/lines2.npz',allow_pickle=True)
class Cell:
    def __init__(s,x,KH=6,N=26,LS=4,Ymax=40.):
        d=D[x].item();s.kap=d['kap'];y0,p,u1=d['y'],d['p'],d['u1'];s.KH=KH;s.N=N;Yc=y0[-1];w=max(.5,Yc/12)
        yg=w*np.sinh(np.arcsinh(Ymax/w)*np.linspace(0,1,N+1));g,gw=np.polynomial.legendre.leggauss(5);h=np.diff(yg);t=(g+1)/2;Y=(yg[:-1,None]+h[:,None]*t).ravel();Wq=(gw*h[:,None]/2).ravel();n=2*N+2;q=len(Y)
        B=np.zeros((3,n,q))
        for i in range(N):
            a=np.array([1-3*t**2+2*t**3,h[i]*(t-2*t**2+t**3),3*t**2-2*t**3,h[i]*(t**3-t**2)]);b=np.array([-6*t+6*t**2,h[i]*(1-4*t+3*t**2),6*t-6*t**2,h[i]*(3*t**2-2*t)])/h[i];c=np.array([-6+12*t,h[i]*(-4+6*t),6-12*t,h[i]*(6*t-2)])/h[i]**2
            B[:,2*i:2*i+4,5*i:5*i+5]=a,b,c
        s.W=Wq;keep={par:[j for j in range(n) if j not in ((0 if par==0 else 1),n-2,n-1)] for par in (0,1)};s.B=[B[:,keep[k%2]] for k in range(2)]            # even k: odd in y (phi(0)=0); odd k: even in y
        ins=Y<=Yc;taper=np.where(Y<.75*Yc,1.,np.where(ins,np.cos(np.pi/2*(Y-.75*Yc)/(.25*Yc))**2,0))
        A={};
        for l in range(LS+1):
            r=CS(y0,p[l].real);im=CS(y0,p[l].imag);yy=np.minimum(Y,Yc);f=lambda m:r(yy,m)+1j*im(yy,m)
            if l==0: U=f(1).real;Uy=f(2).real;A[0]=(np.where(ins,1-(1-U)*taper,1.)+0j,np.where(ins,Uy*taper,0)+0j,0*Y+0j,0*Y+0j)      # (U1,U1y,U2,U2y)
            else:
                P0,P1,P2=f(0)*taper,f(1)*taper,f(2)*taper;b=1j*l*s.kap;A[l]=(P1,P2,b*P0,b*P1);A[-l]=tuple(np.conj(v) for v in A[l])
        s.A=A;s.ks=np.arange(-KH,KH+1);s.dim=[s.B[k%2].shape[1] for k in s.ks];s.off=np.r_[0,np.cumsum(s.dim)]
    def mats(s,a0):
        n=s.off[-1];T=np.zeros((n,n),complex);V=np.zeros((n,n));E=np.zeros((n,n));W=s.W
        for ik,k in enumerate(s.ks):
            H=s.B[k%2];ak=a0-k*s.kap;I=slice(s.off[ik],s.off[ik+1]);V[I,I]=(H[2]*W)@H[2].T+2*ak**2*(H[1]*W)@H[1].T+ak**4*(H[0]*W)@H[0].T;E[I,I]=(H[1]*W)@H[1].T+ak**2*(H[0]*W)@H[0].T
            T[I,I]+=1j*k*Om*E[I,I]
            for ij,j in enumerate(s.ks):
                l=k-j
                if l not in s.A: continue
                G=s.B[j%2];aj=a0-j*s.kap;U1,U1y,U2,U2y=s.A[l];Jx=slice(s.off[ij],s.off[ij+1]);U1x,U2x=-1j*l*s.kap*U1,-1j*l*s.kap*U2
                c1=G[1]*(1j*aj*U1+U1x)+G[2]*U2-1j*aj*G[0]*U1y                                # component 1 of (U.grad u + u.grad U)_k from phi_j
                c2=aj*aj*G[0]*U1-1j*aj*G[1]*U2+G[1]*U2x-1j*aj*G[0]*U2y                        # component 2
                T[I,Jx]+=((H[1]*W)@c1.T)+1j*ak*((H[0]*W)@c2.T)
        return nu*V,E,(T+T.conj().T)/2,(T-T.conj().T)/2j
def negs(M,V):
    d=1/np.sqrt(np.diag(V));return int((np.linalg.eigvalsh(M*d[:,None]*d)<0).sum())
def count(x,eta,gm,a0s,c0=0.,**k):
    s=Cell(x,**k);r0=[];r1=[]
    for a in a0s:
        V,E,P,R=s.mats(a);E=E.copy();o=s.off;i0=s.KH;E[o[i0]:o[i0+1],o[i0]:o[i0+1]]=0;Q=P+(1-eta)*V-c0*E;n0=negs(Q,V);b=n0
        if n0:
            for g in [q*f*gm for f in (.03,.1,.3,1.) for q in (1,-1)]:
                b=min(b,negs(Q+g*R,V))
                if b==0: break
        r0.append(n0);r1.append(b)
    return s,np.array(r0),np.array(r1)
if __name__=='__main__':
    eta,gm,c0=map(float,sys.argv[1:4]);xs=sys.argv[4].split(',');kw=eval('dict(%s)'%(sys.argv[5] if len(sys.argv)>5 else ''))
    for x in xs:
        al=np.unique(np.r_[0,.01,.02,.035,.05,.075,.1,.13,.16,.2,.25,.3,.35,.42,.5,.6,.75,.9,1.1,1.3,1.6])+1e-3;s,r0,r1=count(x,eta,gm,al,c0,**kw);f=lambda r:np.trapezoid(r,al)/np.pi
        print('eta %.2f gm %.2f c0 %.4f %s x=%4s: per unit x: plain %.2f, street-following %.3f ; |a0|<%.2f ; n=%s'%(eta,gm,c0,sys.argv[5] if len(sys.argv)>5 else '',x,f(r0),f(r1),al[r1>0].max() if r1.any() else 0,' '.join(map(str,r1))),flush=True)
