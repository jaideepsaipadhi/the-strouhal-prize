# 889: base defs, k<=4, Gauss-Seidel sweep over the non-k=1 harmonics (replaces block-Jacobi)
def h1(u): return np.sqrt(abs(u@HG.G_red(u)))
def rk(u,ks):
    a,w=gc.unpack_x(R.full(u),S);m=np.zeros(a.shape[0],bool)
    for k_ in ks: m[K+k_]=m[K-k_]=True
    a[~m]=0;return R.red(gc.pack_x(a,0.0,S))
def rkb(u,ks):
    a,w=gc.unpack_x(R.full(u),S);m=np.zeros(a.shape[0],bool)
    for k_ in ks: m[K+k_]=m[K-k_]=True
    a[~m]=0;return R.red(gc.pack_x(a,w,S))
KS=(0,1,2,3,4);NK1=(0,2,3,4);HG.wO2=3.488**2
ORD=tuple(int(t) for t in os.environ.get('GS_ORD','0,2,3,4').split(','))
JT=lambda w:redT.JredT(R,R.full(yv),w,S)
def Srest(b):                       # forward block-GS sweep over ORD: (D+L)^{-1} b
    x=np.zeros(R.N)
    for k_ in ORD:
        r=rk(b-R.Jv(yv,x),(k_,)) if x.any() else rk(b,(k_,))
        x=x+rk(R.pc_apply(r),(k_,))
    return x
def SrestT(w):                      # exact transpose: backward sweep with P_k^T and J^T
    y=np.zeros(R.N)
    for k_ in ORD[::-1]:
        r=rk(w-JT(y),(k_,)) if y.any() else rk(w,(k_,))
        y=y+rk(redT.pcT(R,r),(k_,))
    return y
def Mop(u1):
    u1=rk(u1,(1,));y=Srest(rk(R.Jv(yv,u1),NK1))
    return rk(R.pc_apply(rk(R.Jv(yv,y),(1,))),(1,))
def MopT(w1):
    w1=rk(w1,(1,));a=rk(redT.pcT(R,w1),(1,));b=rk(JT(a),NK1)
    c=SrestT(b);return rk(JT(c),(1,))
p_=rk(np.random.default_rng(5).standard_normal(R.N),NK1);q_=rk(np.random.default_rng(6).standard_normal(R.N),NK1)
print('Srest adj',q_@Srest(p_),p_@SrestT(q_),flush=True)
p1=rk(p_+np.random.default_rng(7).standard_normal(R.N),(1,));q1=rk(np.random.default_rng(8).standard_normal(R.N),(1,))
print('Mop adj',q1@Mop(p1),p1@MopT(q1),flush=True)
