Q=list(np.load('/tmp/gam/M_Q.npy'));H0=np.load('/tmp/gam/M_H.npy');m=40
H=np.zeros((m+1,m));H[:16,:15]=H0
for j in range(15,m):
    w=Mop(Q[j])
    for _ in range(2):
        for i in range(j+1):
            c=Q[i]@HG.G_red(w);H[i,j]+=c;w=w-c*Q[i]
    H[j+1,j]=h1(w);Q.append(w/H[j+1,j])
    if j%5==4: print(j,'ritz:',np.sort(np.abs(np.linalg.eigvals(H[:j+1,:j+1])))[::-1][:12].round(3),flush=True)
V=np.array(Q[:m]).T;np.save('/tmp/gam/M_V40.npy',V);np.save('/tmp/gam/M_H40.npy',H)
Hm=H[:m,:m];Kc=np.linalg.inv(np.eye(m)-Hm)
def MopT(w1):
    w1=rk(w1,(1,));a=rk(redT.pcT(R,w1),(1,));b=rk(redT.JredT(R,R.full(yv),a,S),NK1)
    c=rk(redT.pcT(R,b),NK1);return rk(redT.JredT(R,R.full(yv),c,S),(1,))
def PD(b):
    x0=rk(R.pc_apply(rk(b,NK1)),NK1);y=rk(R.pc_apply(rk(b-R.Jv(yv,x0),(1,))),(1,))
    return x0+y+V@(Kc@(V.T@HG.G_red(Mop(y))))
def PDT(w):
    w1=rk(w,(1,));w1=w1+MopT(HG.G_red(V@(Kc.T@(V.T@w1))))
    a=rk(redT.pcT(R,w1),(1,));return a+rk(redT.pcT(R,rk(w-redT.JredT(R,R.full(yv),a,S),NK1)),NK1)
p=rk(np.random.default_rng(5).standard_normal(R.N),KS);q=rk(np.random.default_rng(6).standard_normal(R.N),KS)
print('adj check',q@PD(p),p@PDT(q),flush=True)
Bd=lambda v:rk(v-PD(R.Jv(yv,v)),KS);BdT=lambda w:rk(w-redT.JredT(R,R.full(yv),PDT(w),S),KS)
v=np.load('/tmp/gam/pwgs_v.npy');print('deflated on GS worst: %.4e'%h1(Bd(v)),flush=True)
v=rk(np.random.default_rng(9).standard_normal(R.N),KS);v/=h1(v)
for it in range(5):
    bv=Bd(v);Gbv=HG.G_red(bv);print('DEFL power %d ratio %.4e'%(it,np.sqrt(abs(bv@Gbv))),flush=True)
    w,_=HG.solve(rk(BdT(Gbv),KS),tol=1e-6);v=rk(w,KS);v/=h1(v)
np.save('/tmp/gam/pwdefl_v.npy',v)
