"""909: total number of negative directions on the whole exterior: inner region (all harmonics coupled, Schur complement on r = R) + outer region (steady flow there, one harmonic at a time).
 usage: join.py inner.npz outer0.npz outer1.npz ..."""
import sys,numpy as np,os
from cell2 import restrict
def refmat(g0,g1,m):
    """line data on grid g0 as a linear function of the data on the refinement g1"""
    nc,nf=len(g0)-1,len(g1)-1;P=np.zeros((2*m*nc+nc+1,2*m*nf+nf+1))
    for n in range(nc):
        i0=int(np.argmin(abs(g1-g0[n])));i1=int(np.argmin(abs(g1-g0[n+1])));R_=restrict(m,(g0[n],g0[n+1]),[(g1[q],g1[q+1]) for q in range(i0,i1)]);cA=np.concatenate([2*m*q+np.arange(m) for q in range(i0,i1)]);P[np.ix_(2*m*n+np.arange(m),cA)]=R_;P[np.ix_(2*m*n+m+np.arange(m),cA+m)]=R_;P[2*m*nc+n,2*m*nf+i0]=1;P[2*m*nc+n+1,2*m*nf+i1]=1
    return P
m=4;A=sys.argv[1:];I=np.load(A[0]);H=int(I['H']);O=[np.load(a) for a in A[1:]];tot=int(I['neg']);n0=len(I['S'])//H;S0=I['S'].reshape(n0,H,n0,H);Ps=[];parts=[];Os=[]
for a in range(H):
    k=(a+1)//2
    if k<len(O): u=np.sort(np.r_[I['th'],O[k]['th']]);u=u[np.r_[True,np.diff(u)>1e-9]]
    else: u=I['th']
    Ps.append(refmat(I['th'],u,m));Os.append(refmat(O[k]['th'],u,m) if k<len(O) else None)
off=np.r_[0,np.cumsum([P.shape[1] for P in Ps])];S=np.zeros((off[-1],off[-1]))
for a in range(H):
    for b in range(H):
        S[off[a]:off[a+1],off[b]:off[b+1]]+=Ps[a].T@S0[:,a,:,b]@Ps[b]
for k,o in enumerate(O):
    assert abs(o['r']-I['r'])<1e-6;h=int(o['H']);nd=len(o['S'])//h;T=o['S'].reshape(nd,h,nd,h);ix=[0] if k==0 else [2*k-1,2*k];parts.append(int(o['neg']))
    for i in range(h):
        for j in range(h): S[off[ix[i]]:off[ix[i]+1],off[ix[j]]:off[ix[j]+1]]+=Os[ix[i]].T@T[:,i,:,j]@Os[ix[j]]
S=.5*(S+S.T);ok=np.diag(S)!=0;S=S[np.ix_(ok,ok)];d=1/np.sqrt(abs(np.diag(S)));w=np.linalg.eigvalsh(S*d[:,None]*d)
print('inner region %d, outer regions %s, line r=%g: %d negative of %d (smallest %s ; next to zero %.2g) ; TOTAL: AT MOST %d NEGATIVE DIRECTIONS'%(tot,parts,I['r'],(w<0).sum(),len(w),np.round(w[:4],3),w[np.argmin(abs(w))],tot+sum(parts)+(w<0).sum()))
