# 728: dot test of one coupled period: <F(Y0,c), (yb, cb)> = <(Y0,c), F^T(yb,cb)>
import numpy as np, sys, time; sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412')
import cpladj as A
rng=np.random.default_rng(5); cr=lambda *s: rng.standard_normal(s)+1j*rng.standard_normal(s); rr=lambda *s: rng.standard_normal(s)
def rcarry(sc=1):
  c=dict(z0=rr(A.N)*sc,emg=rr(2*A.NST)*sc,GK=rr(A.NT)*sc,states=cr(A.NST,A.nb,A.NM)*sc,Qtab=cr(A.NT,A.NM)*sc); c['Qtab'][:,0]=0
  # keep states physically filled (pivot consistent) -- not required for linear test
  return c
Y0=cr(A.nb,A.NM); c=rcarry(); A.DC.tables(A.NT,A.NT)
t=time.time(); y,co=A.period_fwd(Y0,c); print('fwd %.0fs'%(time.time()-t),flush=True)
yb=cr(A.nb,A.NM); cb=rcarry()
t=time.time(); Y0b,cin=A.period_adj(yb,cb); print('adj %.0fs'%(time.time()-t),flush=True)
ipc=lambda a,b: sum(A.ip(a[k],b[k]) for k in a)
lhs=A.ip(y,yb)+ipc(co,cb); rhs=A.ip(Y0,Y0b)+ipc(c,cin)
print('lhs %.12e rhs %.12e rel %.2e'%(lhs,rhs,abs(lhs-rhs)/abs(lhs)))
for k in c: print(k,'%.4e'%A.ip(c[k],cin[k]))
