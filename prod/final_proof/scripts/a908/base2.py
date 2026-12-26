"""908: fine nonlinear outer flow (degree-7 splines).  usage: base2.py KOUT nxi hs tag TRACEFILE [start_tag [steps]]   hs scales the radial steps"""
import sys;sys.path.insert(0,'.')
from osg2 import *
from scipy.linalg import solve_banded
ENDS=[2800,700,450,330,260,200,170,140,125,115,108]
def grid(hs,rmax=float(os.environ.get('RMAX','1e7')),R0=float(os.environ.get('RST','48'))):
    X=[R0,R0+.6,R0+2,R0+6,80,150,400,1500,3200];Hh=[.08,.12,.25,.4,.42,.6,1.1,2.6,4.];r=[R0];h=4*hs
    while r[-1]<3200: r.append(r[-1]+hs*np.interp(r[-1],X,Hh))
    while r[-1]<rmax: h=min(float(os.environ.get('GROW','1.07'))*h,.12*r[-1]);r.append(r[-1]+h)
    return np.array(r)
def make(KO,nxi,hs,Om,c0=2.8,log=print):
    rk=grid(hs);return Outer(rk,[len(rk)-1]+[int(np.searchsorted(rk,ENDS[k-1])) for k in range(1,KO+1)],nxi=nxi,c0=c0,Om=Om,log=log)
def load2(tag,log=lambda *a:None):
    b=np.load('/tmp/w908/base_%s.npz'%tag);G=Outer(b['rk'],[int(x) for x in b['nend']],nxi=int(b['nxi']),c0=float(b['c0']),Om=float(b['Om']),log=log);return G,b['c']
def data(G,z):
    th,_=G.bset();M=int(z['M']);E=np.exp(1j*np.outer(th,np.arange(-M,M+1)));return [G.proj_xi(k,E@z['T'][k,0]) for k in range(G.K+1)],[E@z['om'][k] for k in range(G.K+1)]
def colloc(t):
    n=len(t)-PD-1;gr=np.array([t[i+1:i+PD+1].mean() for i in range(n)]);A=BSpline.design_matrix(np.clip(gr,t[0],t[-1]-1e-12*abs(t[-1])),t,PD).toarray();ab=np.zeros((2*PD+1,n))
    for d in range(-PD,PD+1): v=np.diagonal(A,d);ab[PD-d,max(d,0):max(d,0)+len(v)]=v
    return gr,ab
def interp(G,b):
    """coefficients on G of the solution stored in b (any degree, same angular map c0)"""
    rk,nx0,ne0=b['rk'],int(b['nxi']),[int(x) for x in b['nend']];tb=b['tpd'] if 'tpd' in b.files else 5;p=int(tb);kn=np.log(rk);t=np.r_[[kn[0]]*p,kn,[kn[-1]]*p];xk=np.linspace(0,1,nx0+1);tx=np.r_[[0.]*p,xk,[1.]*p];NRb,NXb=len(t)-p-1,len(tx)-p-1;nx=NXb-2;c=b['c'];o=np.zeros(G.N,complex);off=0;gr,ar=colloc(G.t);gx_,ax=colloc(G.tx);je=np.r_[-1,np.arange(nx),-1];jo=np.r_[0,np.arange(nx),nx-1]
    for k in range(len(ne0)):
        new=int(b['fmt']) if 'fmt' in b.files else 1
        if new>=2: tt=np.r_[[kn[0]]*p,kn[:ne0[k]+1],[kn[ne0[k]]]*p];NRk=len(tt)-p-1;nr=NRk-(2 if new==2 else 0) if k==0 else NRk
        else: tt=t;NRk=NRb;nr=NRb-1 if k==0 else (ne0[k]+p-2 if ne0[k]==ne0[0] else ne0[k])
        q=c[off:off+nr*nx].reshape(nr,nx);off+=nr*nx
        if k>G.K: break
        F=np.zeros((NRk,NXb),complex);j=je if k%2==0 else jo;ok=j>=0;F[:nr,ok]=q[:,j[ok]]
        if k==0: F[nr:]=F[nr-1]
        grk,ark=colloc(G.tk[k])
        V=BSpline(tt,F,p)(np.clip(grk,tt[0],tt[-1]));V=BSpline(tx,V.T,p)(np.clip(gx_,0,1)).T;D=solve_banded((PD,PD),ark,V);D=solve_banded((PD,PD),ax,D.T).T
        j=G.je if k%2==0 else G.jo;n=G.nr[k];w=np.zeros((n,G.nx),complex);cnt=np.zeros(G.nx)
        for a in range(G.NX):
            if j[a]>=0: w[:,j[a]]+=D[:n,a];cnt[j[a]]+=1
        o[G.off[k]:G.off[k+1]]=(w/cnt).ravel()
    o[:G.off[1]]=o[:G.off[1]].real;return o
if __name__=='__main__':
    KO,nxi,hs,tag=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4];z=np.load(sys.argv[5]);log=lambda *a:print(*a,flush=True);G=make(KO,nxi,hs,float(z['Om']),log=log);log('degree %d, knots %d, unknowns %d, lines per harmonic %s'%(PD,len(G.rk),G.N,G.nr));psi0,om0=data(G,z);ip=lambda a,b:np.vdot(a,b).real
    f='/tmp/w908/base_%s.npz'%tag;c=interp(G,np.load(f if os.path.exists(f) else '/tmp/w908/base_%s.npz'%sys.argv[6])) if len(sys.argv)>6 else np.zeros(G.N,complex);NS=int(sys.argv[7]) if len(sys.argv)>7 else 8;fact=False
    for it in range(NS+1):
        t0=time.time();r=G.residual(c,psi0,om0);nr_=[np.linalg.norm(G.get(r,k)) for k in range(KO+1)];log('it %d |res| by k '%it+' '.join('%.1e'%a for a in nr_)+' (%.0fs)'%(time.time()-t0))
        if max(nr_)<1e-10 or it==NS: break
        if it<2: G.factor()
        b_=G.solve(-r);nb=np.linalg.norm(b_);dx=np.zeros(G.N,complex)
        for ref in range(4):
            d,h_=gmres(lambda v:G.solve(G.apply(v)),b_,1e-3,30,ip);dx+=d;log('   gmres %d its -> %.1e (%.0fs)'%(len(h_),h_[-1],time.time()-t0));b_=G.solve(-r-G.apply(dx))
            if np.linalg.norm(b_)<1e-7*nb: break
        c=c+dx;log('   |dx|_inf by k '+' '.join('%.1e'%abs(G.get(dx,k)).max() for k in range(KO+1)));np.savez(f+'.t.npz',c=c,rk=G.rk,nend=G.nend,nxi=nxi,c0=G.c0,Om=G.Om,tpd=PD,fmt=3);os.replace(f+'.t.npz',f)
    log('ALLDONE')
