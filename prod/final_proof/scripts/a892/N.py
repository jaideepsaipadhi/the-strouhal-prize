import json,numpy as np
s=json.loads([l for l in open('/tmp/tail/c1.log') if l.startswith('SUPS')][0][5:])
c=lambda r:sum(r**(l+1)*np.hypot(a,b) for l,(a,b) in enumerate(s))
Om=.383158;nu=.04;eps=.15;lam=4.;L=np.hypot(1,lam)
up=[(2.,12.379),(1.5,12.252)];dn=[(2.,16.578),(1/.6,12.318),(1/.7,12.226)]   # (decay factor, threshold)
def C(k0,th):
    g=(k0-th)*Om
    if g<=0: return np.inf
    c0=L/g;return np.sqrt(c0**2+L*c0/(eps*lam*nu))
print('c(2)=%.3f c(1.667)=%.3f'%(c(2.),c(1/.6)))
for A in (1e2,1e3,1e4):
    for tol in (.05,.3):
        best=None
        for k0 in range(13,30):
            for r,t in up:
                for q,t2 in dn:
                    pre=2*c(r)/r*C(k0,t)*c(q)*C(k0,t2)*c(q)/q*A
                    if np.isfinite(pre):
                        N=k0+max(1,int(np.ceil(np.log(pre/tol)/np.log(r*q))))
                        if best is None or N<best[0]: best=(N,k0,r,q,pre/A)
        print('||A||=%g  tol %.2f -> N=%d (k0=%d, rho %.2f/%.2f, C\'=%.0f)'%((A,tol)+best))
