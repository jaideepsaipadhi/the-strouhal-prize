import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solveh_banded
q=np.load('/tmp/w915/g0.npz');g=q['g'].astype(float);kn=q['kn'];i0=q['i0'];t=q['t'];B0=q['B0'];RT=q['RT'];m=10;PD=11;s_,w_=leggauss(m);NE=len(kn)-1;nx=g.shape[1]//m;h=np.diff(kn);NR=len(t)-PD-1
ab=np.zeros((PD+1,NR));b=np.zeros((NR,g.shape[1]))
for e in range(NE):
    Bw=B0[e]*(w_*h[e]/2)[:,None];Q=Bw.T@B0[e];b[i0[e]:i0[e]+PD+1]+=Bw.T@g[e*m:e*m+m]
    for c in range(PD+1): ab[c,i0[e]:i0[e]+PD+1-c]+=np.diag(Q,-c)
lo,hi=2,NR;A=ab[:,lo:hi].copy()
for c in range(1,PD+1): A[c,hi-lo-c:]=0
p=np.zeros_like(b);p[lo:hi]=solveh_banded(A,b[lo:hi],lower=True);x=((np.arange(nx)[:,None]+(1+s_)/2)/nx).ravel();wx=np.tile(w_,nx)/(2*nx)
gr=np.exp(np.array([t[i+1:i+PD+1].mean() for i in range(NR)]))
V=np.polynomial.legendre.legvander(s_,m-1);Vi=np.linalg.inv(V)
def cumx(f):
    """integral from 0 at the nodes"""
    f=f.reshape(nx,m);c=f@Vi.T;P=np.array([np.polynomial.legendre.legint(np.eye(m)[j],lbnd=-1) for j in range(m)]);Q=np.polynomial.legendre.legvander(s_,m)@P.T;o=(c@Q.T)/(2*nx);T=(f@w_)/(2*nx);return (o+np.r_[0,np.cumsum(T)[:-1]][:,None]).ravel()
np.savez('/tmp/w915/p0.npz',p=p.astype(np.float32),gr=gr)
for R in (75.,300.,500.,1500.,2500.,1e5):
    e=int(np.argmin(abs(np.exp(kn[:-1])-R)));a,bb,gg=RT[e,0,2],RT[e,0,7],RT[e,0,12];th=a*x+bb*np.sinh(gg*x);tx=a+bb*gg*np.cosh(gg*x);D=B0[e][0]@np.stack([cumx(p[i]) for i in range(i0[e],i0[e]+PD+1)]);R2=cumx(D*tx);tot=((D*tx)*wx).sum();R2=R2-tot/np.pi*th;S2=cumx(R2*tx);S2=S2-((S2*tx)*wx).sum()/np.pi
    j=np.r_[5:g.shape[1]:52];print('r=%.4g  weight r(1+rho)=%.2g ; rms S2 %.1e ; D: largest %.1e'%(np.exp(kn[e]),np.exp(kn[e])*(1+kn[e]),np.sqrt((S2**2*tx*wx).sum()),abs(D).max()));print('   theta:g  '+' '.join('%.3g:%.0e'%(th[i],(B0[e][0]@p[i0[e]:i0[e]+PD+1])[i]) for i in j));print('   D  '+' '.join('%.0e'%D[i] for i in j));print('   S2 '+' '.join('%.0e'%S2[i] for i in j))
