"""H2 distance between the old-grid orbit (b894, K26) and the new-grid orbit (b896, K20), pointwise in physical space, by cell."""
from common import *
a=np.load(sys.argv[1]);b=np.load(sys.argv[2]);C0=gc._core_for(os.environ.get('SPECF',SPEC0)%1);C=gc._core_for(SPEC%1);rq,wq=np.asarray(C.rq),np.asarray(C.wq);K=16;M=C.M;ms=np.arange(-M,M+1)[:,None]
ca=padK(a['c'],K);dd=M-C0.M;ca=np.pad(ca,((0,0),(dd,dd),(0,0)));cb=padK(b['c'],K);el=C.basis.elems;H1=np.zeros((K+1,len(rq)));H2=H1.copy();L2=H1.copy();ir=1/rq
E0=[np.asarray(C0.basis.eval(rq,d)).T for d in range(4)];E=[np.asarray(C.basis.eval(rq,d)).T for d in range(4)]
for k in range(K+1):
    p=[cb[K+k]@E[d]-ca[K+k]@E0[d] for d in range(4)];w=2*np.pi*rq*wq*(2 if k else 1)
    L2[k]=(abs(ms*p[0]*ir)**2+abs(p[1])**2).sum(0)*w
    z=p[2]+p[1]*ir-ms**2*p[0]*ir**2;z1=p[3]+p[2]*ir-p[1]*ir**2-ms**2*p[1]*ir**2+2*ms**2*p[0]*ir**3;H1[k]=(abs(z)**2).sum(0)*w;H2[k]=(abs(z1)**2+abs(ms*z*ir)**2).sum(0)*w
print('old-new orbit: |u| %.2e  |vort| %.2e  |grad vort| %.2e   -> H2 ~ %.2e   dOm %.2e'%(*[np.sqrt(x.sum()) for x in (L2,H1,H2)],np.sqrt((L2+H1+H2).sum()),float(b['Om'])-float(a['Om'])))
am=abs(ms[:,0])
print(' by k (grad vort):',' '.join('%.0e'%np.sqrt(v) for v in H2.sum(1)[:12]));ed=[1,2,4,8,24,36,45,48.01];print(' by shell grad vort:',' '.join('%g-%g:%.0e'%(u,v,np.sqrt(H2[:,(rq>=u)&(rq<v)].sum())) for u,v in zip(ed,ed[1:])));print(' by shell u:',' '.join('%g-%g:%.0e'%(u,v,np.sqrt(L2[:,(rq>=u)&(rq<v)].sum())) for u,v in zip(ed,ed[1:])))
