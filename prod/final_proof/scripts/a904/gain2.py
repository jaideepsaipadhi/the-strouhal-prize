"""904: l1(harmonics)->N gain of A_perp = A - U<w,.>.  Extreme points of the l1 ball are single-harmonic forcings, so gain = max over k0 of sup{N(A f): f at +-k0, |f|_{l1}=1}.
 Resolved modes (gkl.py) with k0=0: 2,4,5,6; k0=1: 3,7.  N uses the new k=0 norm of 902.  Forcings at +-k0 have |f|_l1 = sqrt2 |f|_l2."""
import sys;sys.path.insert(0,'../a894')
from space import *
from scipy.optimize import minimize
K=13;S=Space(K);C=S.C;M=S.M;rq,wq=np.asarray(C.rq),np.asarray(C.wq);NH=1024;ms=np.arange(-M,M+1);th=2*np.pi*np.arange(NH)/NH;ct,st=np.cos(th)[:,None],np.sin(th)[:,None];W=2*np.pi*rq*wq/NH;E=[np.asarray(C.basis.eval(rq,d)).T for d in range(4)];m=ms[:,None];ir=1/rq
def g(H): Z=np.zeros((NH,H.shape[1]),complex);Z[ms%NH]=H;return (np.fft.ifft(Z,axis=0)*NH).real
def mean(c0):
    p=[c0@e for e in E];ur=1j*m*p[0]*ir;ut=-p[1];z1=-(p[3]+p[2]*ir-p[1]*ir**2-m*m*(p[1]*ir**2-2*p[0]*ir**3));z=-(p[2]+p[1]*ir-m*m*p[0]*ir**2)
    rr,tr,rt,tt=map(g,(1j*m*(p[1]*ir-p[0]*ir**2),-p[2],(1j*m*ur-ut)*ir,(1j*m*ut+ur)*ir));ur,ut=g(ur),g(ut)
    return np.array([ur*ct-ut*st,ur*st+ut*ct,rr,tr,rt,tt,ct*rr-st*rt,ct*tr-st*tt,g(z1),g(1j*m*z*ir)])
def X0(F):
    L=lambda f,p:((np.abs(f)**p*W).sum())**(1/p)
    return max(3*L(np.hypot(F[0],F[1]),6),4*L(F[1],3),L(np.sqrt((F[2:6]**2).sum(0)),2),L(np.hypot(F[6],F[7]),1.2),L(np.hypot(F[8],F[9]),2))
q=np.load('/tmp/b904_modes.npz');sv,U=q['sv'],q['U'];Gp=[S.gram('L2'),S.gram('H1')-S.gram('L2'),S.gram('W')];f=[mean(S.coef(u[:-1])[K])*s for u,s in zip(U,sv)]
def quad(I):
    Y=[sum(S.gapply(g_,U[i][:-1]) for g_ in Gp) for i in I];return [np.array([[(Y[a][S.sl(k)]@U[I[b]][:-1][S.sl(k)].conj()).real/2*sv[I[a]]*sv[I[b]] for b in range(len(I))] for a in range(len(I))]) for k in range(1,K+1)]
for nm,I,fac in (('k0=0, modes 2,4,5,6',[0,2,3,4],1.),('k0=1, modes 3,7',[1,5],2**-.5),('all resolved, l2 input',[0,1,2,3,4,5],1.)):
    Q=quad(I);Q=[(a+a.T)/2 for a in Q]
    def N(c): c=np.asarray(c)/np.linalg.norm(c);return X0(sum(x*f[i] for x,i in zip(c,I)))+2*sum(np.sqrt(max(c@a@c,0)) for a in Q)
    b=0
    for sd in range(5): 
        c=np.random.default_rng(sd).normal(size=len(I)) if sd else np.eye(len(I))[0]+.01
        r=minimize(lambda c:-N(c),c,method='Nelder-Mead',options=dict(maxiter=250,xatol=1e-3,fatol=.1));b=max(b,-r.fun)
    print('%-24s max N = %.0f, times %.2f = %.0f'%(nm,b,fac,b*fac),flush=True)
w=np.load('/tmp/b894/mode_K13.npz')
