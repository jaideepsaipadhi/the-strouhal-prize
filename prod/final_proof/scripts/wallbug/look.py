import sys, numpy as np
sys.path.insert(0,'/root/cyl/prod'); import spec_core, spec_newton as SN
fs=sys.argv[1]; N=int(sys.argv[2]); K=int(sys.argv[3])
S=spec_core.Spec(N,N+1,K); S.set_conj(on=False); S.RING_S=1.0; S.WAKE_S=1.0; S.set_wake(True)
x=np.load(fs); p,o,D,Om,Re=S.unpack(x)
print(fs,"St=%.5f Re=%.2f D=%.4f"%(Om/np.pi,Re,D))
O=np.fft.fft(o,axis=0)/S.NT
w1=O[1]; rv=(-np.arange(S.Np))%S.Np; w1=0.5*(w1+w1[:,rv]); ph=(w1/np.vdot(w1,w1).real).ravel()
R=S.resid(x,'fixRe',0.0,ph,65.0); print("|R|=%.2e"%np.abs(R).max())
for k in range(K+1):
    print(" k=%d wall<1.05 %.3e  1.05-3 %.3e  3-30 %.3e"%(k,*[np.abs(O[k][m]).max() for m in (S.r<1.05,(S.r>=1.05)&(S.r<3),(S.r>=3)&(S.r<30))]))
