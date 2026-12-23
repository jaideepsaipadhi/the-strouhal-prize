"""nonlinear self-interaction of the slow mode U (unit forcing response), 1-harmonic-exact on a grid: sup|u|, |omega|, |u x omega|_L2 and <w,u x omega>"""
import sys;from space import *
K=13;S=Space(K);q=np.load('/tmp/b894/mode_K13.npz');U=q['U'];w=q['w'];cU=S.coef(U[:-1])
C=S.C;rq,wq=np.asarray(C.rq),np.asarray(C.wq);M=S.M;NT=64;NH=1024;ms=np.arange(-M,M+1);t0,t1=C.basis.trace_idx[:2];cw=np.zeros((2*K+1,353,C.n),complex)
for k in range(K+1):
    X=S.mul(S.V,cl(k),w[S.sl(k)]);v=X[M,t0];X[:,t0]=0;X[M,t0]=v;X[:,t1]=0;cw[K+k]=X
    if k: cw[K-k]=np.conj(X[::-1])
def g(H): Z=np.zeros((NT,NH,H.shape[2]),complex);kk=np.arange(-K,K+1)%NT;Z[np.ix_(kk,ms%NH)]=H;return (np.fft.ifft2(Z,axes=(0,1))*NT*NH).real
Q=QW=O=0.;su=np.zeros(NT);so=0;qs=0.;Oh=0
for a in range(0,len(rq),16):
    r=rq[a:a+16];E=[np.asarray(C.basis.eval(r,d)).T for d in range(3)];p=[cU@e for e in E];m=ms[None,:,None];ur=g(1j*m*p[0]/r);ut=g(-p[1]);om=g(-(p[2]+p[1]/r-m**2*p[0]/r**2));W=2*np.pi*r*wq[a:a+16]/(NT*NH)
    Ar,At=C.test_fields(r);wr=g(np.einsum('mrj,kmj->kmr',Ar,cw,optimize=True));wt=g(np.einsum('mrj,kmj->kmr',At,cw,optimize=True))
    qr,qt=-om*ut,om*ur;Q+=((qr**2+qt**2)*W).sum();QW+=((qr*wr+qt*wt)*W).sum();O+=(om**2*W).sum();su=np.maximum(su,np.sqrt(ur**2+ut**2).max((1,2)));so=max(so,abs(om).max())
n=np.sqrt(O)
print('mode scaled to |omega|=1:  sup|u| %.3e  sup|om| %.3e  |u x om| %.3e  <w,u x om> %.3e   (|omega| at unit forcing %.3e)'%(su.max()/n,so/n,np.sqrt(Q)/n**2,QW/n**2,n))
