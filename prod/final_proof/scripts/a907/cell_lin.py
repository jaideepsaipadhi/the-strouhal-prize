"""907: same coupled count with the LOCAL multiplier J = 1 + eps (d_x + (1/c) d_t), i.e. g(a0) = eps a0.   usage: cell_lin.py eta c0 eps x,x,..."""
from cell import *
eta,c0=map(float,sys.argv[1:3]);al=np.unique(np.r_[0,.02,.05,.075,.1,.13,.16,.2,.25,.3,.35,.42,.5,.6,.75,.9,1.1,1.3,1.6,2.2,3.])+1e-3
for x in sys.argv[4].split(','):
    s=Cell(x);res={float(e):[] for e in sys.argv[3].split(',')}
    for a in al:
        V,E,P,R=s.mats(a);E=E.copy();o=s.off;i0=s.KH;E[o[i0]:o[i0+1],o[i0]:o[i0+1]]=0;Q=P+(1-eta)*V-c0*E
        for e in res: res[e].append(negs(Q+e*a*R,V))
    print('x=%3s eta %.1f c0 %.3f: '%(x,eta,c0)+' | '.join('eps %.2f: %.3f [last a0 %.2f]'%(e,np.trapezoid(r,al)/np.pi,al[np.array(r)>0].max() if any(r) else 0) for e,r in res.items()),flush=True)
