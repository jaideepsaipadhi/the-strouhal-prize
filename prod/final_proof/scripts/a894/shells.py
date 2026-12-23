"""894: |A| for L2 forcing supported in r<R:  = |A w|_{L2(r<R)}, w = full adjoint field.  From the last u (= normalised w) and response of zeig.py."""
from space import *
K=26;S=Space(K);C=S.C;q=np.load(OUT+'/worstA_K26.npz');cu=S.coef(q['u']);rq,wq=np.asarray(C.rq),np.asarray(C.wq);n=1.1250e5
d=np.zeros((6,len(rq)))
for a in range(0,len(rq),16):
    r=rq[a:a+16];Ar,At=C.test_fields(r)
    for k in range(6): c=cu[K+k];d[k,a:a+16]=((abs(np.einsum('mrj,mj->mr',Ar,c))**2+abs(np.einsum('mrj,mj->mr',At,c))**2).sum(0)*2*np.pi*wq[a:a+16]*r)*(2 if k else 1)
D=d.sum(0);print('total',D.sum())
for R in (1.2,2,4,8,12,16,24,30,36,39,42,44,45,46,47,47.9,48.1): print('R=%5.1f  gain %.3e  (k=0 %.1e, k=1 %.1e, k=2 %.1e)'%(R,n*np.sqrt(D[rq<R].sum()),*[n*np.sqrt(d[k][rq<R].sum()) for k in range(3)]))
