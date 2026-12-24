"""903: ring overlap problem with all harmonics |k|<=KK coupled through the orbit's street (dense)."""
import sys;KK=int(sys.argv[4]);RW=sys.argv[5];sys.argv[4]='-1';ar=sys.argv[:]
src=open('ringrows.py').read();i=src.index("sw=np.sqrt");src0=src[:i].replace("ks=[int(v) for v in sys.argv[4].split(',')]","ks=[]");exec(compile(src0,'r','exec'))
c=padK(z['c'],2*KK);TF={}
for q in range(1,2*KK+1):
    for s in (q,-q):
        p=[c[2*KK+s]@e for e in E];ur=1j*m0*p[0]*ir;ut=-p[1];w_=-(p[2]+p[1]*ir-m0**2*p[0]*ir**2);wr_=-(p[3]+p[2]*ir-p[1]*ir**2-m0**2*(p[1]*ir**2-2*p[0]*ir**3));TF[s]=(ur,ut,wr_,1j*m0*w_*ir,w_)
nk=2*KK+1;S=n*N;G=np.zeros((nk*S,nk*S),np.complex64);di=RW=='dir'
for a in range(nk):
    k=a-KK;G[a*S:(a+1)*S,a*S:(a+1)*S]=lin(k,di) if k>=0 else 0
    if k<0:                                                                  # real field: A_{-k}(m,m') = conj A_k(-m,-m')
        Z=lin(-k,di).reshape(n,N,n,N)[:,::-1][:,:,:,::-1].conj();G[a*S:(a+1)*S,a*S:(a+1)*S]=Z.reshape(S,S)
    for b in range(nk):
        if a==b: continue
        F=TF[a-b];B=np.zeros((n,N,n,N),complex)
        for i in range(1,n-2):
            o=-(D2[i]+D[i]*ir[i])[None]+(ms**2*ir[i]**2)[:,None]*I[i];o1=-(D3[i]+D2[i]*ir[i]-D[i]*ir[i]**2)[None]+(ms**2)[:,None]*(D[i]*ir[i]**2-2*I[i]*ir[i]**3);t=[T(f,i) for f in F]
            for l in range(n):
                if i>1: B[i,:,l,:]=t[0]*o1[:,l]+t[1]*(1j*ms*ir[i]*o[:,l])+t[2]*(1j*ms*ir[i]*I[i,l])-t[3]*D[i,l]
                B[i,M,l,:]=t[0][M]*o[:,l]+t[4][M]*(1j*ms*ir[i]*I[i,l])
        G[a*S:(a+1)*S,b*S:(b+1)*S]=B.reshape(S,S)
sc=1/abs(G).max(1);G*=sc[:,None];lu=sl.lu_factor(G,overwrite_a=True,check_finite=False);print('LU ok',G.shape,flush=True)
sw=np.sqrt(2*np.pi*r*wq);nf_=max(3,n//2);Pl=np.polynomial.legendre.legvander(x,nf_-1);Q=np.linalg.qr(sw[:,None]*Pl)[0]/sw[:,None];mm=1j*ms;sg=np.array([1 if (a-KK)%2==0 else -1 for a in range(nk)])[:,None,None]
pj=lambda f:[(f[0]+sg*f[0][:,:,::-1])/2,(f[1]-sg*f[1][:,:,::-1])/2]
def fwd(f):
    fr,ft=[np.einsum('ij,ajm->aim',Q,v) for v in f];q=np.einsum('ij,ajm->aim',D,r[None,:,None]*ft)*ir[None,:,None]-mm*ir[None,:,None]*fr;q[:,[0,1,n-2,n-1]]=0;q[:,:,M]=ft[:,:,M];q[:,[0,n-2,n-1],M]=0;return q.ravel()*sc
def adj(y):
    q=(y*sc).reshape(nk,n,N).copy();e=q[:,:,M].copy();e[:,[0,n-2,n-1]]=0;q[:,[0,1,n-2,n-1]]=0;q[:,:,M]=0;ft=r[None,:,None]*np.einsum('ji,ajm->aim',D,ir[None,:,None]*q);ft[:,:,M]+=e;return [np.einsum('ji,ajm->aim',Q,v) for v in (np.conj(-mm)*ir[None,:,None]*q,ft)]
rng=np.random.default_rng(0);f=pj([rng.normal(size=(nk,nf_,N))+0j for _ in range(2)]);s=0
for it in range(60):
    nf=np.sqrt(sum((abs(v)**2).sum() for v in f));f=[v/nf for v in f];psi=sl.lu_solve(lu,fwd(f).astype(np.complex64),check_finite=False).reshape(nk,n,N).astype(complex)
    vr,vt=mm*ir[None,:,None]*psi*sw[None,:,None],-np.einsum('ij,ajm->aim',D,psi)*sw[None,:,None];s0,s=s,np.sqrt((abs(vr)**2+abs(vt)**2).sum())
    y=np.conj(mm)*ir[None,:,None]*(vr*sw[None,:,None])-np.einsum('ji,ajm->aim',D,vt*sw[None,:,None]);f=pj(adj(sl.lu_solve(lu,y.ravel().astype(np.complex64),trans=2,check_finite=False).astype(complex)))
    if abs(s-s0)<1e-3*s: break
print('coupled |k|<=%d L=%g M=%d n=%d %s: gain |f|->|v| %.1f (its %d), share per k %s'%(KK,L,M,n,RW,s,it,np.round((abs(vr)**2+abs(vt)**2).sum((1,2))/s**2,2)),flush=True)
