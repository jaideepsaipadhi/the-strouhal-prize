import sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np, form
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a919')
import flow2,point2
F=flow2.orbit()
for r0,r1,q0,q1,K in ((1.0,1.05,.5,.6,8),(1.3,1.36,2.,2.1,8),(3,3.1,.2,.3,8),(20,20.5,.05,.08,6),(70,71,.02,.03,5),(130,131,.01,.02,3),(420,422,.004,.006,1),(2000,2050,.001,.003,1)):
    c=point2.Cell(F,np.log(r0),np.log(r1),q0,q1,nq=2,ns=12);C2,_=point2.matrix(c,K);m=form.Modes(24);rr=c.r[::2];n=len(c.r)
    B=form.base(rr,c.th.reshape(2,2))                                                     # (7, KB+1, n, m)
    C1=[]
    for a in range(2):
        for b in range(2): C1.append(form.cform(m,rr[a:a+1],c.th[2*a+b:2*a+b+1],B[:,:,a:a+1,b]))
    C1=[x[0] if isinstance(x,tuple) else x for x in C1];C1=np.concatenate(C1)[:,:,:2*K+1,:,:2*K+1]
    s=np.sqrt(np.einsum('qgcgc->qgc',np.maximum(C2,0)).max(0)+1e-300);d=abs(C1-C2).max(0);sc=abs(C2).max(0)
    print('r %g theta %g K %d : max |C| %.3g, max difference %.1e'%(r0,q0,K,abs(C2).max(),d.max()),' by groups',np.array2string(d.max((1,3)).max(1),precision=1))
