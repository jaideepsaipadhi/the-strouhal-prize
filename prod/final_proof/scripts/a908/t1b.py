import sys,time;sys.path.insert(0,'.')
from osg2 import *
rk=np.exp(np.linspace(np.log(48),np.log(120),61));G=Outer(rk,[60,60,50,40],nxi=30);rng=np.random.default_rng(0)
# smooth random base: mean only first -> the factorisation must invert apply exactly
def smooth(scale,kk):
    c=np.zeros(G.N,complex)
    for k in kk:
        a=np.zeros((G.nr[k],G.nx),complex);i=np.arange(G.nr[k])[:,None]/G.nr[k];j=np.arange(G.nx)[None]/G.nx
        for q in range(4): a+=(rng.normal()+1j*rng.normal()*(k>0))*np.sin((q+1)*np.pi*i+rng.normal())*np.sin(np.pi*(q+1)*j+.3*(k%2))*np.exp(-20*(j-.2)**2)
        if k==0:a=a.real
        c[G.off[k]:G.off[k+1]]=(scale*a).ravel()
    return c
b0=smooth(.5,[0]);G.setbase(b0);G.factor(dtype=np.complex128)
x=smooth(1.,[0,1,2,3]);t=time.time();y=G.apply(x);t=time.time()-t;z=G.solve(y)
for k in range(4): print('k',k,'inverse of apply (mean flow only): rel err %.1e'%(abs(G.get(z-x,k)).max()/abs(G.get(x,k)).max()))
print('apply %.2fs'%t)
# derivative test of the nonlinear residual
b1=smooth(.3,[0,1,2,3]);psi0=[np.zeros(G.nx)]*4;om0=[np.zeros(G.ns)]*4;h=1e-4
rp=G.residual(b1+h*x,psi0,om0);rm=G.residual(b1-h*x,psi0,om0);G.setbase(b1);y=G.apply(x);print('linearisation vs difference of residual: rel %.1e'%(np.linalg.norm((rp-rm)/(2*h)-y)/np.linalg.norm(y)))
G.factor(dtype=np.complex64);t=time.time();z=G.solve(y);print('solve %.2fs'%(time.time()-t))
ip=lambda a,b:np.vdot(a,b).real
x2,h_=gmres(lambda v:G.solve(G.apply(v)),G.solve(y),1e-6,60,ip);print('gmres its %d, err %.1e'%(len(h_),np.linalg.norm(x2-x)/np.linalg.norm(x)))
