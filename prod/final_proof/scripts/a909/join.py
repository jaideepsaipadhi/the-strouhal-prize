"""909: total number of negative directions on the whole exterior: inner region (harmonics coupled, functionals as a border, Schur complement on r = R) + outer region (steady flow there, one harmonic at a time).
 usage: join.py inner.npz outer0.npz outer1.npz ..."""
import sys,numpy as np,os
from cell2 import restrict,condense
def refmat(g0,g1,m):
    """line data on grid g0 as a linear function of the data on the refinement g1"""
    nc,nf=len(g0)-1,len(g1)-1;P=np.zeros((2*m*nc+nc+1,2*m*nf+nf+1))
    for n in range(nc):
        i0=int(np.argmin(abs(g1-g0[n])));i1=int(np.argmin(abs(g1-g0[n+1])));R_=restrict(m,(g0[n],g0[n+1]),[(g1[q],g1[q+1]) for q in range(i0,i1)]);cA=np.concatenate([2*m*q+np.arange(m) for q in range(i0,i1)]);P[np.ix_(2*m*n+np.arange(m),cA)]=R_;P[np.ix_(2*m*n+m+np.arange(m),cA+m)]=R_;P[2*m*nc+n,2*m*nf+i0]=1;P[2*m*nc+n+1,2*m*nf+i1]=1
    return P
m=4;A=sys.argv[1:];I=np.load(A[0]);H=int(I['H']);nB=int(I['nB']) if 'nB' in I.files else 0;O=[np.load(a) for a in A[1:]];tot=int(I['neg']);SI=I['S'];nl=len(SI)-nB;n0=nl//H;S0=SI[:nl,:nl].reshape(n0,H,n0,H);SB=SI[:nl,nl:].reshape(n0,H,nB);Ps=[];parts=[];Os=[]
for a in range(H):
    k=(a+1)//2
    if k<len(O): u=np.sort(np.r_[I['th'],O[k]['th']]);u=u[np.r_[True,np.diff(u)>1e-9]]
    else: u=I['th']
    Ps.append(refmat(I['th'],u,m));Os.append(refmat(O[k]['th'],u,m) if k<len(O) else None)
off=np.r_[0,np.cumsum([P.shape[1] for P in Ps])];N=off[-1];S=np.zeros((N+nB,N+nB))
for a in range(H):
    for b in range(H): S[off[a]:off[a+1],off[b]:off[b+1]]+=Ps[a].T@S0[:,a,:,b]@Ps[b]
    S[off[a]:off[a+1],N:]=Ps[a].T@SB[:,a];S[N:,off[a]:off[a+1]]=S[off[a]:off[a+1],N:].T
S[N:,N:]=SI[nl:,nl:]
for k,o in enumerate(O):
    assert abs(o['r']-I['r'])<1e-6*I['r'];h=int(o['H']);nd=len(o['S'])//h;T=o['S'].reshape(nd,h,nd,h);ix=[0] if k==0 else [2*k-1,2*k];parts.append(int(o['neg']))
    for i in range(h):
        for j in range(h): S[off[ix[i]]:off[ix[i]+1],off[ix[j]]:off[ix[j]+1]]+=Os[ix[i]].T@T[:,i,:,j]@Os[ix[j]]
S=.5*(S+S.T);ok=np.diag(S)[:N]!=0;ix=np.r_[np.where(ok)[0],N+np.arange(nB)];S=S[np.ix_(ix,ix)];nk=int(ok.sum());d=1/np.sqrt(abs(np.diag(S)[:nk]));w=np.linalg.eigvalsh(S[:nk,:nk]*d[:,None]*d);print('inner region %d, outer regions %s, line r=%g: %d negative of %d (smallest %s ; next to zero %.2g) ; TOTAL without functionals: AT MOST %d NEGATIVE DIRECTIONS'%(tot,parts,I['r'],(w<0).sum(),nk,np.round(w[:4],3),w[np.argmin(abs(w))],tot+sum(parts)+(w<0).sum()))
if nB: F,q=condense(S,nk);w=np.linalg.eigvalsh(4*F-np.diag(2/I['beta']));t=tot+sum(parts)+q;print('WITH THE %d FUNCTIONALS: %d NEGATIVE DIRECTIONS LEFT (pivots %d + border %d - %d) ; border eigenvalues next to 0: %s'%(nB,t+(w<0).sum()-nB,t,(w<0).sum(),nB,' '.join('%.2g'%v for v in w[np.argsort(abs(w))[:6]])))
