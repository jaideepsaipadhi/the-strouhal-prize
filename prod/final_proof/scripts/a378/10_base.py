def h1(u): return np.sqrt(abs(u@HG.G_red(u)))
def rk(u,ks):
    a,w=gc.unpack_x(R.full(u),S);m=np.zeros(a.shape[0],bool)
    for k_ in ks: m[K+k_]=m[K-k_]=True
    a[~m]=0;return R.red(gc.pack_x(a,0.0,S))
for kk in (0,1,2):
    u=rk(np.random.default_rng(kk).standard_normal(R.N),(kk,));u/=h1(u);print('k',kk,'random |(I-PJ0)u| %.3e'%h1(rk(u-R.pc_apply(R.Jv(y0,u)),(kk,))),flush=True)
KS=(0,1,2);NK1=(0,2)
def Mop(u1):
    u1=rk(u1,(1,));y=rk(R.pc_apply(rk(R.Jv(yv,u1),NK1)),NK1)
    return rk(R.pc_apply(rk(R.Jv(yv,y),(1,))),(1,))
