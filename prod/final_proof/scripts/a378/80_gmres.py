# right-preconditioned GMRES on k<=2 coupled system with PD (deflated GS) and with plain P; H1 inner product
import numpy as np
V40=np.load('/tmp/gam/M_V40.npy');H40=np.load('/tmp/gam/M_H40.npy');Kc=np.linalg.inv(np.eye(40)-H40[:40,:40])
def PD(b):
    x0=rk(R.pc_apply(rk(b,NK1)),NK1);y=rk(R.pc_apply(rk(b-R.Jv(yv,x0),(1,))),(1,))
    return x0+y+V40@(Kc@(V40.T@HG.G_red(Mop(y))))
def gm(Pf,b,its,tag):
    beta=h1(b);Vs=[b/beta];Hh=np.zeros((its+1,its));zs=[]
    for j in range(its):
        z=Pf(Vs[j]);w=rk(R.Jv(yv,z),KS)
        for _ in range(2):
            for i in range(j+1): c=Vs[i]@HG.G_red(w);Hh[i,j]+=c;w=w-c*Vs[i]
        Hh[j+1,j]=h1(w);Vs.append(w/Hh[j+1,j])
        e=np.zeros(j+2);e[0]=beta;y,res,_,_=np.linalg.lstsq(Hh[:j+2,:j+1],e,rcond=None)
        print(tag,'it',j+1,'rel res %.3e'%(np.linalg.norm(Hh[:j+2,:j+1]@y-e)/beta),flush=True)
    np.save('/tmp/gam/gm_%s_H.npy'%tag,Hh)
b=rk(np.random.default_rng(31).standard_normal(R.N),KS)
gm(PD,b,30,'PD')
gm(lambda u:R.pc_apply(rk(u,KS)),b,30,'P')
