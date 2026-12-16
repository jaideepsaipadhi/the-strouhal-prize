def MopT(w1):
    w1=rk(w1,(1,));a=rk(redT.pcT(R,w1),(1,));b=rk(redT.JredT(R,R.full(yv),a,S),NK1)
    c=rk(redT.pcT(R,b),NK1);return rk(redT.JredT(R,R.full(yv),c,S),(1,))
def PDT(w):
    w1=rk(w,(1,));w1=w1+MopT(HG.G_red(V40@(Kc.T@(V40.T@w1))))
    a=rk(redT.pcT(R,w1),(1,));return a+rk(redT.pcT(R,rk(w-redT.JredT(R,R.full(yv),a,S),NK1)),NK1)
JT=lambda w:rk(redT.JredT(R,R.full(yv),rk(w,KS),S),KS)
m=30;b=rk(np.random.default_rng(31).standard_normal(R.N),KS);beta=h1(b);Vs=[b/beta];Zs=[];Hh=np.zeros((m+1,m))
for j in range(m):
    z=PD(Vs[j]);Zs.append(z);w=rk(R.Jv(yv,z),KS)
    for _ in range(2):
        for i in range(j+1): c=Vs[i]@HG.G_red(w);Hh[i,j]+=c;w=w-c*Vs[i]
    Hh[j+1,j]=h1(w);Vs.append(w/Hh[j+1,j])
Vm=np.array(Vs).T;Zm=np.array(Zs).T;Hp=np.linalg.pinv(Hh)
print('built recycle space, sigma_min(Hbar)=%.3e'%np.linalg.svd(Hh,compute_uv=False)[-1],flush=True)
def AA(bb): t=Hp@(Vm.T@HG.G_red(bb));x=Zm@t;return x+PD(bb-rk(R.Jv(yv,x),KS))
def AAT(w):
    p=PDT(w);q=w-JT(p) if False else None
    s=Zm.T@(w-JT(p));return p+HG.G_red(Vm@(Hp.T@s))
p_=rk(np.random.default_rng(5).standard_normal(R.N),KS);q_=rk(np.random.default_rng(6).standard_normal(R.N),KS)
print('adj check',q_@AA(p_),p_@AAT(q_),flush=True)
Ba=lambda v:rk(v-AA(R.Jv(yv,v)),KS);BaT=lambda w:rk(w-JT(AAT(w)),KS)
v=rk(np.random.default_rng(9).standard_normal(R.N),KS);v/=h1(v)
for it in range(6):
    bv=Ba(v);Gbv=HG.G_red(bv);print('RECYC power %d ratio %.4e'%(it,np.sqrt(abs(bv@Gbv))),flush=True)
    w,_=HG.solve(rk(BaT(Gbv),KS),tol=1e-6);v=rk(w,KS);v/=h1(v)
np.save('/tmp/gam/pwrec_v.npy',v);np.save('/tmp/gam/rec_V.npy',Vm);np.save('/tmp/gam/rec_Z.npy',Zm);np.save('/tmp/gam/rec_H.npy',Hh)
