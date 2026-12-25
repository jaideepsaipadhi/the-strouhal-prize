"""908: new closure data for the interior solve from an outer solution, with the feedback removed on the known directions: delta g = (I-T)^-1 (Gamma(orbit) - g_used).
 usage: newg.py OUTERTAG TRACEFILE GUSED OUT      (env g6)"""
import sys;sys.path.insert(0,'../a894');sys.path.insert(0,'.')
from common import *
import gal_bc as gb
from osg2 import *
from base2 import load2
from svdg import pack,unpack
tag,trf,gused,out=sys.argv[1:5];z=np.load(trf);M,R=int(z['M']),float(z['R']);G,c=load2(tag);m=np.arange(-M,M+1);cl=gb.closure_for(M,R,50.);D=float(z['D']) if 'D' in z.files else float(np.load('../../data/session_894/coupling/s7_gout.npz')['D']);s=np.zeros(2*M+1,complex);s[M+1],s[M-1]=1/2j,-1/2j;KN=G.K
def ext(k):
    n=8*M;th=np.pi*(np.arange(n)+.5)/n;T=G.traces(k,G.get(c,k),th);sg=-1 if k%2==0 else 1;E=np.exp(-1j*np.outer(m,th));return (T@E.T+sg*(T@np.conj(E).T))/(2*n)
gA=np.zeros((2*KN+1,2*M+1),complex);gB=gA.copy();u=np.load(gused);Ku,Mu=int(u['K']),int(u['M']);A0=np.zeros_like(gA);B0=A0.copy()
for k in range(KN+1):
    T=ext(k);o,or_=gb.omega_from_psi(T,R,M);nn=np.linalg.norm;print('k %d: jumps |[psi_r]| %.2e of %.1e  |[om_r]| %.2e of %.1e   (data: psi %.0e om %.0e)'%(k,nn(T[1]-z['T'][k][1]),nn(z['T'][k][1]),nn(or_-z['omr'][k]),nn(z['omr'][k]),nn(T[0]-z['T'][k][0]),nn(o-z['om'][k])))
    if k==0: T[0]+=R*s;T[1]+=s
    A,B=cl.rows(k,G.Om,T,D);gA[KN+k],gB[KN+k]=A,B;A0[KN+k],B0[KN+k]=(u['gA'][Ku+k],u['gB'][Ku+k]) if k<=Ku else (0*A,0*B)
    A0[KN+k][M]=A[M]                                        # m=0 of row A is not used
    if k:
        for X in (gA,gB,A0,B0): X[KN-k]=np.conj(X[KN+k][::-1])
dA,dB=gA-A0,gB-B0;print('defect of the closure data by k: A '+' '.join('%.1e'%np.linalg.norm(dA[KN+k]) for k in range(KN+1))+' | B '+' '.join('%.1e'%np.linalg.norm(dB[KN+k]) for k in range(KN+1)))
Ms=176;sl_=slice(M-Ms,M+Ms+1);d=pack(dA[KN-3:KN+4,sl_],dB[KN-3:KN+4,sl_]);rd=lambda f:np.array([pack(a,b) for a,b in zip(*(np.load(f)[t] for t in ('gA','gB')))]);Gs=np.concatenate([np.load('/tmp/w908/G1.npz')['G'],np.load('/tmp/w908/G2.npz')['G']]);T=np.concatenate([rd('/tmp/w908/g1.npz'),rd('/tmp/w908/g2.npz')]);A=(Gs-T).T;a,*_=np.linalg.lstsq(A,d,rcond=None);corr=Gs.T@a-A@a;print('feedback correction / defect: %.2f ; defect inside the known span to %.2f'%(np.linalg.norm(corr)/np.linalg.norm(d),np.linalg.norm(d-A@a)/np.linalg.norm(d)))
cA,cB=unpack(corr,3,Ms);dA[KN-3:KN+4,sl_]+=cA;dB[KN-3:KN+4,sl_]+=cB
K=max(KN,Ku);nA=np.zeros((2*K+1,2*M+1),complex);nB=nA.copy();nA[K-Ku:K+Ku+1]=u['gA'];nB[K-Ku:K+Ku+1]=u['gB'];nA[K-KN:K+KN+1]=A0+dA;nB[K-KN:K+KN+1]=B0+dB
np.savez(out,gA=nA,gB=nB,K=K,M=M,Om=G.Om,D=D);print('written',out,'K',K)
