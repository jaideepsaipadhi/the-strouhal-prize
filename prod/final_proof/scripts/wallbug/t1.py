from lin import *
Om=0.44; nu=2/65.
for warp in (True, False):
  for N in (24,32,40):
    S = mkS(N, warp=warp); n=S.Nx*S.Np
    for k in (0,2,4):
        A = linop(S,k,Om,nu)
        U,s,Vh = np.linalg.svd(A)
        v = Vh[-1].conj(); om = np.abs(v[n:]).reshape(S.Nx,S.Np); ps=np.abs(v[:n]).reshape(S.Nx,S.Np)
        prof = om.max(1)/om.max()
        i=np.argmax(om.max(1))
        print("warp=%d N=%d k=%d smin=%.2e s2=%.2e cond=%.1e  om-peak r=%.3f  prof(r<1.05)=%.2f"%(warp,N,k,s[-1],s[-2],s[0]/s[-1],S.r[i],prof[S.r<1.05].max()), flush=True)
