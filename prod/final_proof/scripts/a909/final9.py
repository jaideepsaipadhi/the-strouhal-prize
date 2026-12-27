"""909, last step of condition (A): the Schur complement on the line r = R (cell2.py with SAVE, functionals as a border, free data) plus the contribution of the region r > R (Lemma 5: tail9.corner).
 Counts the negative directions that are left among all fields.        usage: final9.py FILE  "t1:w1,t2:w2"   (angles in units of 1/sqrt(R) if > 3.2, else radians; weights with sum 1)"""
import sys;import numpy as np;from tail9 import corner,bound
q=np.load(sys.argv[1]);S=q['S'];g=q['th'];R=float(q['r']);nB=int(q['nB']);beta=q['beta'];n0=int(q['neg']);N=len(S)-nB;m=4;nc=len(g)-1;assert N==2*m*nc+nc+1 and int(q['H'])==1
S=.5*(S+S.T);S[N:,N:]-=np.diag(1/(2*beta));P=bound(R);T=np.zeros(N)
for a in sys.argv[2].split(','):
    t,w=[float(v) for v in a.split(':')];n=int(abs(g*(np.sqrt(R) if t>3.2 else 1)-t).argmin());c=w*corner(R,g[n],P);T[2*m*nc+n]+=c;print('tail term %.3g psi^2 at theta = %.4g (theta sqrt(R) = %.3g) ; for psi = y: %.4g'%(c,g[n],g[n]*np.sqrt(R),c*(R*np.sin(g[n]))**2))
ok=np.r_[np.diag(S)[:N]!=0,np.ones(nB,bool)]
def left(f,full=False):
    M=S.copy();M[np.arange(N),np.arange(N)]+=f*T;M=M[np.ix_(ok,ok)];d=1/np.sqrt(abs(np.diag(M)));w=np.linalg.eigvalsh(M*d[:,None]*d);return n0+int((w<0).sum())-nB
print('R = %g: %d negative pivots inside, %d functionals'%(R,n0,nB));print('negative directions left:  without the tail term %d ;  with it %d ;  with half of it %d'%(left(0),left(1),left(.5)))
lo,hi=1e-3,1.
if left(1)==0:
    for _ in range(40): mid=np.sqrt(lo*hi);lo,hi=(lo,mid) if left(mid)==0 else (mid,hi)
    print('smallest fraction of the tail term that is enough: %.3f'%hi)
D=np.where(ok[:N])[0];A=S[np.ix_(D,D)]+np.diag(T[D]);B=S[N:,N:]-S[N:][:,D]@np.linalg.solve(A,S[D][:,N:]);w=np.linalg.eigvalsh(4*B);print('functionals after elimination of the last line: eigenvalues next to 0: '+' '.join('%.3g'%v for v in w[np.argsort(abs(w))[:4]])+' ; negative %d'%(w<0).sum())
