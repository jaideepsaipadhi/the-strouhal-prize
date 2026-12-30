# last matrix of the first program: W1 = -(F' K^-1 F) for the 35 functionals (40 digits), and its critical factor of beta
import numpy as np,sys
from flint import arb,arb_mat,ctx
ctx.prec=200
def last(f,tail=()):
    q=np.load(f);S,Sl=q['S'],q['Sl'];nB=int(q['nB']);ns=int(q['nslot']);N=len(S)-nB;g=q['th'];nc=len(g)-1
    ok=np.where(np.diag(S)[:N]!=0)[0];F=np.arange(N,N+nB-ns);sl=np.arange(N+nB-ns,N+nB);used=int(q['neg']);o=np.r_[ok,F];n=len(ok)
    M=[[arb(float(S[i,j]))+arb(float(Sl[i,j])) for j in o] for i in o]
    for th,c in tail:
        k=2*4*nc+int(abs(g*np.sqrt(float(q['r']))-th).argmin()) if th>3.2 else 2*4*nc+int(abs(g-th).argmin());a=list(o).index(k);M[a][a]=M[a][a]+arb(c)
    neg=0
    for a in range(n):
        p=M[a][a]
        if not p>0: neg+=1
        ra=M[a]
        for i in range(a+1,len(o)):
            f_=(M[i][a]/p).mid();Mi=M[i]
            for j in range(i,len(o)): Mi[j]=(Mi[j]-f_*ra[j]).mid()
            Mi[a]=arb(0)
        for i in range(a+1,len(o)):
            for j in range(a+1,i): M[i][j]=M[j][i]
    W=np.array([[float(M[n+i][n+j].mid()) for j in range(35)] for i in range(35)]);return (W+W.T)/2,int(q['count'])+used,neg
b=np.load('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909/beta916.npz')['beta'][:35];qb=np.sqrt(2*b)
if __name__=='__main__':
    f=sys.argv[1];W,c,n=last(f,((173,1.41e-12),(1.05,4.92e-16)) if 'S5' in f else ());np.save('/tmp/w919/W1_%s.npy'%f.split('/')[-1][:2],W)
    cnt=lambda s:c+n+(np.linalg.eigvalsh(W*qb*qb[:,None]*s-np.eye(35))<0).sum()-35
    w=np.linalg.eigvalsh(W*qb*qb[:,None]);print(f,'smallest eigenvalues of (2 beta)^1/2 W (2 beta)^1/2 :',w[:5],'largest',w[-1])
    lo,hi=0,3
    for _ in range(60):
        m=(lo+hi)/2
        if cnt(m)<=0: hi=m
        else: lo=m
    print('directions without functionals',c,'+',n,'; critical factor of beta in the first program',hi)
