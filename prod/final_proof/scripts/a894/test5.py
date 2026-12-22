from space import *
K=4;S=Space(K);cp,Om=orbit(K);gc.set_phase_ref(S.S,cp);x=gc.pack_x(cp,Om,S.S);rng=np.random.default_rng(0)
def rn():
    z=rng.standard_normal(S.N)+1j*rng.standard_normal(S.N);z[S.sl(0)]=z[S.sl(0)].real;return z
a,b=rn(),rn();r,p=S.J(x,a,.7);t=time.time();zt,o=S.JT(x,b,.3);print('JT %.1fs'%(time.time()-t));l=np.vdot(b,r).real+.3*p;q=np.vdot(zt,a).real+.7*o;print('dot test',l,q,abs(l-q)/abs(l))
