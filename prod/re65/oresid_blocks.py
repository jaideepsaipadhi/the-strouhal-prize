"""oresid_: per-harmonic / per-row-block residual of the old FD orbit (few seconds)."""
import numpy as np, omann, orbit
X=np.load('orbit_Re50_64x32_R100_K3.npy'); phi=np.load('orbit_Re50_phi_64x32_R100.npy')
Re=X[-1].real; a=omann.Ann(64,32,100.0,2.0/Re,0.0,a=0.75); orbit.K=3
print('len X',len(X),'n',a.n,'expect',2*a.n*4+3,'D Om Re',X[-3:].real, 'fix',getattr(a,'fix',None))
amp=np.vdot(phi,X[3*a.n:4*a.n]); print('<phi,om1>=',amp)
for eps in (0.0, amp.real):
    F=orbit.resid(a,X,eps,phi); n=a.n; Nr,Nt=64,32
    print('eps=%.6g max|F|=%.3e  scale max|X|=%.3e'%(eps,abs(F).max(),abs(X).max()))
    for k in range(4):
        for nm,o in (('G',0),('F',n)):
            B=abs(F[2*n*k+o:2*n*k+o+n]).reshape(Nr,Nt)
            print('  k=%d %s wall %.2e int %.2e outer %.2e'%(k,nm,B[0].max(),B[1:-1].max(),B[-1].max()))
    print('  drag %.2e amp %.2e %.2e'%tuple(abs(F[-3:])))
# A/B: old quadrature Lam = E |m| Ei (pre-03:18 omann), patched onto the SAME object for all harmonics
import types
def old_symbol(self, _orig=omann.Ann.symbol):
    _orig(self); ms=self._ms
    Ei=np.exp(-1j*np.outer(ms,self.th))*(self.gp*self.dphi/(2*np.pi))[None,:]
    self.Lam=np.real(self._E@np.diag(np.abs(ms).astype(float))@Ei); return self
a.symbol=types.MethodType(old_symbol,a); a.symbol()
F=orbit.resid(a,X,amp.real,phi); n=a.n
print('OLD Lam: max|F|=%.3e'%abs(F).max())
for k in range(4): print('  k=%d G outer %.2e'%(k,abs(F[2*n*k:2*n*k+n]).reshape(64,32)[-1].max()))
