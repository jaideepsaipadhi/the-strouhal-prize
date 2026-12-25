"""908: nonlinear outer flow r>48 from the orbit's (psi, om) on r=48.  usage: base.py KOUT nxi c0 h0 tag"""
import sys;sys.path.insert(0,'.')
from osg import *
def grid(h0,rmax=1e5,R0=48.):
    r=[R0];h=lambda x:h0*(1 if x<150 else 1+(x-150)/250*.6 if x<400 else 1.6+(x-400)/600*.8 if x<1000 else 2.4) if x<1500 else .12*x*min(1,(2.4*h0/(.12*1500))*(x/1500)**2.5)
    while r[-1]<rmax: r.append(r[-1]+h(r[-1]))
    return np.array(r)
def data(G,z,scale=1.):
    th,_=G.bset();M=int(z['M']);m=np.arange(-M,M+1);E=np.exp(1j*np.outer(th,m));psi0=[G.proj_xi(k,E@z['T'][k,0]) for k in range(G.K+1)];om0=[E@z['om'][k] for k in range(G.K+1)];return psi0,om0
ENDS=[1500,520,300,220,180,150]
def make(KO,nxi,c0,h0,Om,rmax=1e5,log=print):
    rk=grid(h0,rmax);G=Outer(rk,[len(rk)-1]+[int(np.searchsorted(rk,ENDS[k-1])) for k in range(1,KO+1)],nxi=nxi,c0=c0,Om=Om,log=log);return G
if __name__=='__main__':
    KO,nxi,c0,h0,tag=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),sys.argv[5];z=np.load('/tmp/w908/trace_g6.npz');log=lambda *a:print(*a,flush=True)
    G=make(KO,nxi,c0,h0,float(z['Om']),log=log);log('knots',len(G.rk),'unknowns',G.N,'nq,ns',G.nq,G.ns);psi0,om0=data(G,z);c=np.zeros(G.N,complex);ip=lambda a,b:np.vdot(a,b).real
    if len(sys.argv)>6: c=np.load(sys.argv[6])['c'];assert len(c)==G.N
    wt=np.ones(G.N)
    for it in range(14):
        t0=time.time();r=G.residual(c,psi0,om0);nr_=[np.linalg.norm(G.get(r,k)) for k in range(KO+1)];log('it %d |res| by k '%it+' '.join('%.1e'%a for a in nr_))
        if max(nr_)<2e-9: break
        if it<9: G.factor()
        b=G.solve(-r)
        for ref in range(3):                                                     # outer correction loop: complex64 factors, double residuals
            if ref==0: dx=np.zeros(G.N,complex);b_=b
            else: b_=G.solve(-r-G.apply(dx))
            if ref and np.linalg.norm(b_)<1e-10*np.linalg.norm(b): break
            d,h_=gmres(lambda v:G.solve(G.apply(v)),b_,1e-4,40,ip);dx+=d;log('   gmres %d its -> %.1e (%.0fs)'%(len(h_),h_[-1],time.time()-t0))
        c=c+dx;log('   |dx|_inf by k '+' '.join('%.1e'%abs(G.get(dx,k)).max() for k in range(KO+1)))
        np.savez('/tmp/w908/base_%s.npz'%tag,c=c,rk=G.rk,nend=G.nend,nxi=nxi,c0=c0,Om=G.Om)
