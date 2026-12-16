# right-preconditioned GMRES on k<=2 coupled system with PD (deflated GS) and with plain P; H1 inner product
import numpy as np
V40=np.load('/tmp/gam/M_V40.npy');H40=np.load('/tmp/gam/M_H40.npy');Kc=np.linalg.inv(np.eye(40)-H40[:40,:40])
def PD(b):
    x0=rk(R.pc_apply(rk(b,NK1)),NK1);y=rk(R.pc_apply(rk(b-R.Jv(yv,x0),(1,))),(1,))
    return x0+y+V40@(Kc@(V40.T@HG.G_red(Mop(y))))

def MopT(w1):
    w1=rk(w1,(1,));a=rk(redT.pcT(R,w1),(1,));b=rk(redT.JredT(R,R.full(yv),a,S),NK1)
    c=rk(redT.pcT(R,b),NK1);return rk(redT.JredT(R,R.full(yv),c,S),(1,))
def PDT(w):
    w1=rk(w,(1,));w1=w1+MopT(HG.G_red(V40@(Kc.T@(V40.T@w1))))
    a=rk(redT.pcT(R,w1),(1,));return a+rk(redT.pcT(R,rk(w-redT.JredT(R,R.full(yv),a,S),NK1)),NK1)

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
DFT=lambda w:rkb(redT.JredT(R,R.full(yv),rkb(w,KS),S),KS)
Pb=mkPb(PD);tP=rk(PD(rk(g,KS)),KS);den=phi@PD(rk(g,KS))
el=np.zeros(R.N);el[-1]=1.0
def PbT(w):
    c=(w@(eO-tP))/den
    return rk(PDT(rk(w,KS)+c*phi),KS)-c*el
p_=rkb(np.random.default_rng(5).standard_normal(R.N),KS);q_=rkb(np.random.default_rng(6).standard_normal(R.N),KS)
print('Pb adj check',q_@Pb(p_),p_@PbT(q_),' DF adj',q_@DF(p_),p_@DFT(q_),flush=True)
Bb=lambda v:rkb(v-Pb(DF(v)),KS);BbT=lambda w:rkb(w-DFT(PbT(w)),KS)
v=rkb(np.load('/tmp/gam/pwdefl_v.npy'),KS);v/=h1(v)
for it in range(6):
    bv=Bb(v);Gbv=HG.G_red(bv);print('BORDERED PD power %d ratio %.4e'%(it,np.sqrt(abs(bv@Gbv))),flush=True)
    w,_=HG.solve(rkb(BbT(Gbv),KS),tol=1e-6);v=rkb(w,KS);v/=h1(v)
np.save('/tmp/gam/pwbord_v.npy',v)
