def PD(b):
    x0=Srest(rk(b,NK1));y=rk(R.pc_apply(rk(b-R.Jv(yv,x0),(1,))),(1,))
    return x0+y+V40@(Kc@(V40.T@HG.G_red(Mop(y))))
def PDT(w):
    w1=rk(w,(1,));w1=w1+MopT(HG.G_red(V40@(Kc.T@(V40.T@w1))))
    a=rk(redT.pcT(R,w1),(1,));return a+SrestT(rk(w-JT(a),NK1))
eO=rkb(np.zeros(R.N),KS);a0,_=gc.unpack_x(R.full(eO),S);eO=R.red(gc.pack_x(a0*0,1.0,S))
g=rkb(R.Jv(yv,eO),KS);g[-1]=0.0
phi=rkb(JT(np.eye(1,R.N,R.N-1).ravel()),KS)
DF=lambda v:rkb(R.Jv(yv,v),KS)
DFT=lambda w:rkb(JT(rkb(w,KS)),KS)
tP=rk(PD(rk(g,KS)),KS);den=phi@tP
def Pb(b):
    r=rk(b,KS);s=b[-1];x0=PD(r);om=(phi@x0-s)/den
    return rk(x0-om*tP,KS)+om*eO
el=np.zeros(R.N);el[-1]=1.0
def PbT(w):
    c=(w@(eO-tP))/den
    return rk(PDT(rk(w,KS)+c*phi),KS)-c*el
p_=rkb(np.random.default_rng(5).standard_normal(R.N),KS);q_=rkb(np.random.default_rng(6).standard_normal(R.N),KS)
print('Pb adj',q_@Pb(p_),p_@PbT(q_),' DF adj',q_@DF(p_),p_@DFT(q_),flush=True)
Bb=lambda v:rkb(v-Pb(DF(v)),KS);BbT=lambda w:rkb(w-DFT(PbT(w)),KS)
