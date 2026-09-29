import sys, os, numpy as np, time
sys.path.insert(0, os.environ.get('CORE','/root/cyl/prod')); sys.path.insert(1,'/root/cyl/prod')
import spec_core, spec_pc, spec_newton as SN
print("core:",spec_core.__file__)
fs,N,K,out=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]; maxit=int(sys.argv[5]) if len(sys.argv)>5 else 6
S=spec_core.Spec(N,N+1,K); S.set_conj(on=False); S.RING_S=1.0; S.WAKE_S=1.0; S.set_wake(True); spec_pc.PcHarm.WAKE_DEFAULT=True
x=np.load(fs)
if len(x)!=2*S.nf+3:
    N0,K0=int(sys.argv[6]),int(sys.argv[7]); S0=spec_core.Spec(N0,N0+1,K0); x=spec_core.prolong(S0,x,S)
x=SN.S_proj(S,x)
o=S.unpack(x)[1]; w1=np.fft.fft(o,axis=0)[1]/S.NT; rv=(-np.arange(S.Np))%S.Np; w1=0.5*(w1+w1[:,rv]); ph=(w1/np.vdot(w1,w1).real).ravel()
t=time.time()
x,nr,_=SN.newton(S,x,'fixRe','harm',None,phiref=ph,Ret=65.0,tol=1e-9,maxit=maxit,fix=True,verbose=True)
print("final |R| %.2e  %.1fs"%(nr,time.time()-t)); np.save(out,x)
