"""908: closure data at r=48 from an outer solution that starts at r=44 (overlapping exchange).   usage: newg2.py OUTERTAG ORBIT OUT      env g6"""
import sys;OUTG=sys.argv[3];sys.argv=['x',sys.argv[2],sys.argv[1]];exec(open('ring.py').read().split("def rows(f,r,w,L):")[0]);import gal_bc as gb
N=12;x=np.cos(np.pi*(np.arange(N)+.5)/N)*.6;f=outer(48.+x,N=4096);ch=np.polynomial.chebyshev
def at(F): sh=F.shape;c_=ch.chebfit(x/.6,F.reshape(-1,sh[-1]).T,N-1);return ch.chebval(0.,c_).reshape(sh[:-1]),(ch.chebval(0.,ch.chebder(c_))/.6).reshape(sh[:-1])
ur,_=at(f[0]);ut,_=at(f[1]);om,omr=at(f[2]);R=48.;cl=gb.closure_for(M,R,50.);z=np.load('/tmp/w908/trace_h7.npz');D=float(z['D']);gA=np.zeros((2*KO+1,2*M+1),complex);gB=gA.copy();s=np.zeros(2*M+1,complex);s[M+1],s[M-1]=1/2j,-1/2j
T0=gb.trace_coeffs(C.basis,cb,R)
for k in range(KO+1):
    psi=np.where(m!=0,ur[KO+k]*R/np.where(m!=0,1j*m,1),0);p1=-ut[KO+k];p2=-om[KO+k]-p1/R+m**2*psi/R**2;p3=-omr[KO+k]-p2/R+p1/R**2+m**2*p1/R**2-2*m**2*psi/R**3;A,B=cl.rows(k,Om,np.array([psi,p1,p2,p3]),D)
    Tk=T0[K+k].T.copy()+(gb._base_trace(R,M) if k==0 else 0);A1,B1=cl.rows(k,Om,Tk,D);print('k %d: |A_ext-A_in| %.1e of %.1e (|m|<16: %.1e) ; |B_ext-B_in| %.1e of %.1e (|m|<16: %.1e)'%(k,np.linalg.norm((A-A1)[m!=0]),np.linalg.norm(A),np.linalg.norm((A-A1)[(m!=0)&(abs(m)<16)]),np.linalg.norm(B-B1),np.linalg.norm(B),np.linalg.norm((B-B1)[abs(m)<16])));A[M]=A1[M];gA[KO+k],gB[KO+k]=A,B
    if k: gA[KO-k],gB[KO-k]=np.conj(A[::-1]),np.conj(B[::-1])
np.savez(OUTG,gA=gA,gB=gB,K=KO,M=M,Om=Om,D=D);print('written')
