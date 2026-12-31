"""923: the products that were left out in the residuals of the 35 solutions (paper, Section 11, small term (c)): tails of the harmonics 3 to 5 for r > 719.87 times the vorticity of the flow.
 1. guaranteed bound of |W0 (719.87/r)^2|_2 on the upper half plane from the cellwise bounds of the flow (tables of oscb.py):  |W0| = |2 S12 - 2 d_y u1| <= 2 S0 + 2 u1y ; the same for the oscillating part with B2 (root mean square of the gradient).
 2. for comparison the value itself, without error bounds:  W0 = - psi_tt/(4 r) in parabolic coordinates x + i y = (s + i t)^2 ; psi from the second program of the flow (flow2.py).
 The tails are smaller than 1e-7 (719.87/r)^2 (sizes in run/joinx.log).  Contribution to R: 2 C0^(-1/2) 1e-7 |W (719.87/r)^2|_2.
 usage: wakeprod.py f2_4a.npz f2_5a.npz f2_5b.npz   (environment FLOW9)"""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a919');import numpy as np,flow2
R=719.87;tot=osc=0
for f in sys.argv[1:]:
    z=np.load(f);c=dict(zip(z['names'].item().split(),z['t'].T));ra=np.maximum(c['ra'],R);ok=c['rb']>R;w=(R/ra)**4*(c['rb']**2-ra**2)/2*(c['th1']-c['th0'])
    tot+=((2*c['S0']+2*c['u1y'])**2*w)[ok].sum();osc+=(2*c['B2']**2*w)[ok].sum();top=c['rb'].max()
print('guaranteed: |W0 (719.87/r)^2|_2 <= %.3f , oscillating part <= %.1e  (r < %.4g ; the rest is smaller than 1e-6) ; contribution to R <= %.2e'%(tot**.5,osc**.5,top,2/.002**.5*1e-7*(tot**.5+osc**.5)))
F=flow2.Flow(os.environ['FLOW9'].split(',')[:1],os.path.join(os.path.dirname(flow2.__file__),'wakepot.npz'));n=48;T=1.8;x=np.cos(np.pi*np.arange(n+1)/n);t=T*(1+x)/2
X=np.tile(x,(n+1,1)).T;q=np.r_[2,np.ones(n-1),2]*(-1.)**np.arange(n+1);DM=np.outer(q,1/q)/(X-X.T+np.eye(n+1));DM-=np.diag(DM.sum(1));DM*=2/T
w=np.array([(2/n)*sum((1. if a not in (0,n) else .5)*2/(1-a*a)*np.cos(a*np.pi*j/n) for a in range(0,n+1,2)) for j in range(n+1)]);w[[0,-1]]/=2;w*=T/2      # rule of Clenshaw and Curtis
g,v=np.polynomial.legendre.leggauss(12);tot=0;e=np.geomspace(R,199296.8,25)
for a,b in zip(e[:-1],e[1:]):
    for u,h in zip(g,v):
        r=np.exp(np.log(a)+np.log(b/a)*(1+u)/2);s=np.sqrt(r-t*t);p=np.asarray(F.values(np.array([r]),2*np.arctan2(t,s))).reshape(-1,n+1)[0];W=-(DM@(DM@p))/(4*r);tot+=(W*W*2*r/s*w).sum()*(R/r)**4*h*np.log(b/a)/2*r
print('value (no error bounds): %.3f ; contribution to R %.1e'%(tot**.5,2/.002**.5*1e-7*tot**.5))
