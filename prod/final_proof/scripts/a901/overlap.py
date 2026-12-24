"""903 overlap lemma, strain check: sigma(L)=sup over t and 48-L<r<48 of the largest eigenvalue of -sym grad u (= sqrt(e11^2+e12^2) in 2D), against nu*(pi^2/L^2-1/(4 r1^2))."""
import sys;sys.path.insert(0,'../a894')
from common import *
K=16;z=np.load(OUT+'/orbit_s5.npz');c=padK(z['c'],K);C=gc._core_for(SPEC%1);M=C.M;ms=np.arange(-M,M+1)[:,None];r=np.linspace(38,48,81);ir=1/r;E=[np.asarray(C.basis.eval(r,d)).T for d in range(3)];NH=1024;NTt=96
def g(H): Z=np.zeros((NH,H.shape[1]),complex);Z[ms[:,0]%NH]=H;return np.fft.ifft(Z,axis=0)*NH
A=np.zeros((2,2*K+1,NH,len(r)),complex)
for k in range(-K,K+1):
    p=[c[K+k]@e for e in E];ur=1j*ms*p[0]*ir;ut=-p[1];rr=1j*ms*(p[1]*ir-p[0]*ir**2);tr=-p[2];rt=(1j*ms*ur-ut)*ir
    A[0,K+k]=g(rr);A[1,K+k]=g((tr+rt)/2)                      # e_rr (= -e_tt), e_rt
ph=np.exp(1j*np.outer(2*np.pi*np.arange(NTt)/NTt,np.arange(-K,K+1)));best=np.zeros(len(r));am=best.copy()
S=np.sqrt(np.einsum('tk,knr->tnr',ph,A[0]).real**2+np.einsum('tk,knr->tnr',ph,A[1]).real**2);best=S.max((0,1));mean=np.sqrt(A[0,K].real**2+A[1,K].real**2).max(0)
print('  L    sup strain (all t)   mean flow only   nu*lambda1(L)   ratio')
for L in (1,1.5,2,2.5,3,4,6,10):
    m=r>=48-L-1e-9;lam=.04*(np.pi**2/L**2-1/(4*(48-L)**2));print('%4.1f %14.4f %16.4f %14.4f %10.2f'%(L,best[m].max(),mean[m].max(),lam,best[m].max()/lam))
