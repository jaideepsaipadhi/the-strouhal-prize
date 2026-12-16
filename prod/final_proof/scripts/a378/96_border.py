HG.wO2=3.488**2
# bordered system DF=[J g; phi 0] on k<=2 + Omega; bordered PC built on PD (deflated GS) and on plain P
def rkb(u,ks):
    a,w=gc.unpack_x(R.full(u),S);m=np.zeros(a.shape[0],bool)
    for k_ in ks: m[K+k_]=m[K-k_]=True
    a[~m]=0;return R.red(gc.pack_x(a,w,S))
eO=rkb(np.zeros(R.N),KS);a0,_=gc.unpack_x(R.full(eO),S);eO=R.red(gc.pack_x(a0*0,1.0,S))
g=rkb(R.Jv(yv,eO),KS);g[-1]=0.0   # Omega column (state part)
phi=rkb(redT.JredT(R,R.full(yv),np.eye(1,R.N,R.N-1).ravel(),S),KS)  # phase row as vector
print('|g|',h1(rk(g,KS)),'phase row norm',np.linalg.norm(phi),'phi.eO',phi@eO,flush=True)
def mkPb(Pf):
    t=Pf(rk(g,KS));den=phi@t
    def Pb(b):
        r=rk(b,KS);s=b[-1];x0=Pf(r);om=(phi@x0-s)/den
        return rk(x0-om*t,KS)+om*eO
    return Pb
DF=lambda v:rkb(R.Jv(yv,v),KS)
for nm_,Pf in [('PD',PD),('P',lambda u:rk(R.pc_apply(rk(u,KS)),KS))]:
    Pb=mkPb(Pf)
    for sd in (1,2,3):
        v=rkb(np.random.default_rng(sd).standard_normal(R.N),KS);v/=h1(v)
        print(nm_,'bordered random |(I-Pb DF)v| %.3e'%h1(v-Pb(DF(v))),flush=True)
    for fn in ('/tmp/gam/pwc2_v.npy','/tmp/gam/pwgs_v.npy','/tmp/gam/pwdefl_v.npy'):
        try:
            v=rkb(np.load(fn),KS);v/=h1(v);print(nm_,'bordered on',fn.split('/')[-1],'%.3e'%h1(v-Pb(DF(v))),flush=True)
        except Exception as e: print(e)
