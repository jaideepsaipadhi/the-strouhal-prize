import sys;from common import *;from pc import PC
K=int(sys.argv[1]);ks=eval(sys.argv[2])
R=Reduced(SPEC%K,r_d=8.0,M_in=96,n=40,s=1.2,m0=16);cp,Om=orbit(K);cm=np.zeros_like(cp);cm[K]=cp[K];gc.set_phase_ref(R.S,cp)
y0=R.red(gc.pack_x(cm,Om,R.S));P=PC(R,Om,ks)
for k in ks:
    rng=np.random.default_rng(k);u=np.zeros_like(cp);o=P.o[k%2];z=rng.standard_normal(o[-1])+1j*rng.standard_normal(o[-1])
    P.fromk(u,k,z);ur=R._proj(gf.pack(gf.P_S(gf.make_real(u),-1),-1),0.);f=R.Jv(y0,ur);f[-1]=0
    uc=P.rhs(ur);zz=P.tok(uc,k,False);g=P.tok(P.rhs(f),k);h=P.F[k]['A']@zz
    w=P.apply(f,[k]);w[-1]=0
    print('k=%d block vs gal J0: %.1e   ||(I-PJ0)u||/||u|| %.1e'%(k,np.linalg.norm(g-h)/np.linalg.norm(g),np.linalg.norm(w-ur)/np.linalg.norm(ur)),flush=True)
