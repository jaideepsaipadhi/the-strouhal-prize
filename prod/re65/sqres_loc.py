import numpy as np, sqsys, orbit
X=np.load('orbit_Re50_64x32_R100_K3.npy'); phi=np.load('orbit_Re50_phi_64x32_R100.npy')
S=sqsys.SqSys(phi=phi); x=S.from_X(X); F=S.F(x); n=S.n; Nr,Nt=S.Nr,S.Nt
blocks=[('k0 psi',0),('k0 om',n)]; o=2*n
for k in range(1,4):
  for nm in ['Re psi','Im psi','Re om','Im om']: blocks.append(('k%d %s'%(k,nm),o)); o+=n
for nm,s in blocks:
  b=np.abs(F[s:s+n]).reshape(Nr,Nt); i=np.unravel_index(b.argmax(),b.shape)
  rm=b.max(axis=1); top=np.argsort(rm)[::-1][:3]
  print('%-12s max %.3e at (ir,it)=%s ; rows by max: %s'%(nm,b.max(),i,[(int(j),'%.2e'%rm[j]) for j in top]))
print('D row %.2e phase %.2e'%(F[-2],F[-1]))
b=F[0:n].reshape(Nr,Nt); print('k0 psi outer row (ir=Nr-1):',np.round(b[-1],2))
print('frac |F|_2^2 in k0 psi outer row:', (b[-1]**2).sum()/(F**2).sum())
# identity check: residual = (Lam_new - Lam_old) psi~_0(R)
a=S.a; ms=a._ms; Ei=np.exp(-1j*np.outer(ms,a.th))*(a.gp*a.dphi/(2*np.pi))[None,:]
Lold=np.real(a._E@(np.diag(np.abs(ms).astype(float))@Ei))
pt=x[0:n].reshape(Nr,Nt)[-1]; pred=(a.Lam-Lold)@pt
print('max|F_outer - dLam psi~0(R)| =%.2e ; |psi~0(R)|max=%.2f ; |dLam|_inf=%.2f'%(np.abs(b[-1]-pred).max(),np.abs(pt).max(),np.abs(a.Lam-Lold).sum(1).max()))
print('dLam sin(th) max: %.2e'%np.abs((a.Lam-Lold)@np.sin(a.th)).max())
