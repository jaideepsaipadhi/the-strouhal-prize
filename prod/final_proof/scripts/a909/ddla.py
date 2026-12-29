"""916: matrices in double-double arithmetic (ddla.c): the condensed matrices of the cells and the elimination.
 Why: in the data of a cell (edge moments, corner values) a slowly varying field is a sum of terms that cancel to about 1e-7 of their size.  A bound of the rounding errors relative to the size of the terms must be far below that; in double precision it is not (it costs up to 0.3 |v|^2 per cell for a uniform velocity v).
 usage as a program: tests"""
import os,ctypes,subprocess;import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));SO=os.environ.get('DDSO','/tmp/w916/ddla.so')
if not os.path.exists(SO): subprocess.check_call(['gcc','-O3','-march=native','-ffp-contract=off','-fopenmp','-shared','-fPIC','-o',SO,HERE+'/ddla.c','-lm'])
_l=ctypes.CDLL(SO);_i=ctypes.c_long;_l.dd_chol.restype=ctypes.c_long;_p=lambda a:a.ctypes.data_as(ctypes.c_void_p);LD=np.longdouble;UU=2.**-106                                                                            # u^2
def two(a,b): s=a+b;t=s-a;return s,(a-(s-t))+(b-t)
class DD:
    """hi + lo"""
    __array_ufunc__=None
    def __init__(s,h,l=None): s.h=h;s.l=np.zeros_like(h) if l is None else l
    @staticmethod
    def of(x):
        """from a long double array"""
        x=np.asarray(x);h=x.astype(float);return DD(h,(x-h).astype(float)) if x.dtype==LD else DD(h.copy())
    shape=property(lambda s:s.h.shape);T=property(lambda s:DD(s.h.T,s.l.T));ndim=property(lambda s:s.h.ndim)
    def __len__(s): return len(s.h)
    def __getitem__(s,i): return DD(s.h[i],s.l[i])
    def __setitem__(s,i,v): v=v if isinstance(v,DD) else DD(np.asarray(v,float));s.h[i]=v.h;s.l[i]=v.l
    def copy(s): return DD(s.h.copy(),s.l.copy())
    def reshape(s,*a): return DD(s.h.reshape(*a),s.l.reshape(*a))
    def transpose(s,*a): return DD(s.h.transpose(*a),s.l.transpose(*a))
    def __neg__(s): return DD(-s.h,-s.l)
    def __add__(s,o):
        o=o if isinstance(o,DD) else DD(np.asarray(o,float));h,t=two(s.h,o.h);t=t+(s.l+o.l);r=h+t;return DD(r,t-(r-h))
    __radd__=__add__
    def __sub__(s,o): return s+(-o if isinstance(o,DD) else DD(-np.asarray(o,float)))
    def __mul__(s,o):
        """entry by entry (o: DD, array or number)"""
        o=o if isinstance(o,DD) else DD(np.asarray(o,float));p=s.h*o.h;c=134217729.;a=c*s.h;a=a-(a-s.h);b=c*o.h;b=b-(b-o.h);a2,b2=s.h-a,o.h-b;e=((a*b-p)+a*b2+a2*b)+a2*b2;e=e+(s.h*o.l+s.l*o.h);r=p+e;return DD(r,e-(r-p))
    __rmul__=__mul__
    def __matmul__(s,o): return gemm(s,o)
    def __rmatmul__(s,o): return gemm(DD(np.asarray(o,float)),s)
    def d(s): return s.h+s.l
    def pad(s,w): return DD(np.pad(s.h,w),np.pad(s.l,w))
def cc(a): return DD(np.ascontiguousarray(a.h),np.ascontiguousarray(a.l))
def gemm(A,B,C=None,sg=1.,lower=False):
    """C + sg A B"""
    A=A if isinstance(A,DD) else DD(np.asarray(A,float));B=cc(B if isinstance(B,DD) else DD(np.asarray(B,float)));A=cc(A);p,K=A.shape;q=B.shape[1];C=DD(np.zeros((p,q))) if C is None else cc(C).copy()
    _l.dd_gemm(_i(p),_i(q),_i(K),_p(A.h),_p(A.l),_i(K),_i(1),_p(B.h),_p(B.l),_i(q),_p(C.h),_p(C.l),_i(q),ctypes.c_double(sg),ctypes.c_int(int(lower)));return C
def syrk(Y,C=None,sg=1.):
    """C + sg Y^T Y (symmetric)"""
    Y=cc(Y);K,p=Y.shape;C=DD(np.zeros((p,p))) if C is None else cc(C).copy();_l.dd_gemm(_i(p),_i(p),_i(K),_p(Y.h),_p(Y.l),_i(1),_i(p),_p(Y.h),_p(Y.l),_i(p),_p(C.h),_p(C.l),_i(p),ctypes.c_double(sg),ctypes.c_int(1))
    for a in (C.h,C.l): i=np.triu_indices(p,1) if p<3000 else None;_sym(a)
    return C
def _sym(a,b=512):
    n=len(a)
    for i in range(0,n,b):
        q=a[i:i+b,i:i+b];q[:]=np.tril(q)+np.tril(q,-1).T
        for j in range(0,i,b): a[j:j+b,i:i+b]=a[i:i+b,j:j+b].T
def chol(A,mx=0):
    """lower factor of A + sum_q s_q^2 e_j(q) e_j(q)^T with at most mx pivots changed: (L, j, s) ; L = None if that is not enough"""
    A=cc(A).copy();n=len(A);j=np.zeros(max(mx,1),ctypes.c_long);q=np.zeros(max(mx,1));c=np.zeros(1,ctypes.c_long);r=_l.dd_chol(_i(n),_p(A.h),_p(A.l),_i(n),_i(mx),_p(j),_p(q),_p(c));return (A if r==0 else None),j[:c[0]],q[:c[0]]
def trsm(L,B):
    B=cc(B).copy();L=cc(L);_l.dd_trsm(_i(len(L)),_i(B.shape[1]),_p(L.h),_p(L.l),_i(len(L)),_p(B.h),_p(B.l),_i(B.shape[1]));return B
# --- the maps of cell2.py in long double precision
class LegL:
    def __init__(s,n,h):
        i=np.arange(n+1,dtype=LD);h=LD(h);s.c=np.sqrt((2*i+1)/h);s.ep=s.c.copy();s.em=s.c*np.where(np.arange(n+1)%2,-1,1);D=np.zeros((n+1,n+1),LD)
        for a in range(n+1):
            for l in range(a-1,-1,-2): D[a,l]=2/h*np.sqrt(LD((2*a+1)*(2*l+1)))
        s.D=D;s.D2=np.array([[(D[a]*D[:,b]).sum() for b in range(n+1)] for a in range(n+1)],LD);s.n=n;s.h=h
    def at(s,x):
        x=np.asarray(x,LD);P=[np.ones_like(x),x]
        for k in range(1,s.n): P.append(((2*k+1)*x*P[k]-k*P[k-1])/LD(k+1))
        return np.stack(P[:s.n+1])*s.c[:,None]
class _np:
    """numpy with long double defaults for the copies of the functions of cell2.py"""
    def __getattr__(s,k): return getattr(np,k)
    def zeros(s,a,dtype=LD): return np.zeros(a,dtype)
def _ldmat(A,B): return np.array([[(A[i]*B[:,j]).sum() for j in range(B.shape[1])] for i in range(A.shape[0])],LD) if B.ndim==2 else np.array([(A[i]*B).sum() for i in range(A.shape[0])],LD)
_t=open(HERE+'/cell2.py').read();_a=_t.index('def sets(s)');_b=_t.index('\ngq=lambda');_ns=dict(np=_np(),Leg=LegL);exec(_t[_a:_b].replace('def tmap','def tmapL'),_ns);tmapL=_ns['tmapL']              # the same text as in cell2.py
def gaussL(n):
    x=np.polynomial.legendre.leggauss(n)[0].astype(LD)
    for _ in range(3):
        P0,P1=np.ones_like(x),x.copy()
        for k in range(1,n): P0,P1=P1,((2*k+1)*x*P1-k*P0)/LD(k+1)
        dP=n*(x*P1-P0)/(x*x-1);x=x-P1/dP
    P0,P1=np.ones_like(x),x.copy()
    for k in range(1,n): P0,P1=P1,((2*k+1)*x*P1-k*P0)/LD(k+1)
    dP=n*(x*P1-P0)/(x*x-1);return x,2/((1-x*x)*dP*dP)
def restrictL(m,coarse,fine):
    a,b=[LD(v) for v in coarse];h=b-a;o=np.zeros((m,m*len(fine)),LD);x,w=gaussL(m+1);Lc=LegL(m-1,h)
    for q,(c,d) in enumerate(fine): c,d=LD(c),LD(d);t=c+(d-c)*(x+1)/2;P=Lc.at(2*(t-a)/h-1);p=LegL(m-1,d-c).at(x)*w*(d-c)/2;o[:,q*m:(q+1)*m]=_ldmat(P,p.T)
    return o
from flint import arb,ctx as _ctx
def _ob(a): return np.array([[arb(0)]*a[1] for _ in range(a[0])],object) if len(a)==2 else np.array([arb(0)]*int(np.prod(a)),object).reshape(a)
class LegA:
    """class Leg of cell2.py with entries in ball arithmetic"""
    def __init__(s,n,h):
        c=[(arb(2*i+1)/h).sqrt() for i in range(n+1)];s.c=np.array(c,object);s.ep=s.c.copy();s.em=np.array([v if i%2==0 else -v for i,v in enumerate(c)],object);D=_ob((n+1,n+1))
        for a in range(n+1):
            for l in range(a-1,-1,-2): D[a,l]=2/h*arb((2*a+1)*(2*l+1)).sqrt()
        s.D=D;s.D2=D@D;s.n=n;s.h=h
class _npA:
    def __getattr__(s,k): return getattr(np,k)
    def zeros(s,a): return _ob(a if isinstance(a,tuple) else (a,))
_nA=dict(np=_npA(),Leg=LegA);exec(_t[_a:_b].replace('def tmap','def tmapA'),_nA)
def ddof(a):
    """object array of balls -> DD (relative error below 2^-104 ; the balls have 200 bits)"""
    b=[arb(v) for v in a.ravel()];h=np.array([float(v.mid()) for v in b]);l=np.array([float((v-arb(x)).mid()) for v,x in zip(b,h)]);return DD(h.reshape(a.shape),l.reshape(a.shape))
_tc={}
def tmapD(sd,ra,rb,t0,t1):
    """the map of cell2.tmap for the exact cell  ln ra < rho < ln rb , t0 < theta < t1"""
    k=(sd,float(ra),float(rb),float(t0),float(t1))
    if k not in _tc:
        _ctx.prec=200;_tc.clear();_tc[k]=ddof(_nA['tmapA'](sd,(arb(k[2])/arb(k[1])).log(),arb(k[4])-arb(k[3])))
    return _tc[k]
if __name__=='__main__':
    import time;rng=np.random.default_rng(0)
    for n in (300,1500,3000):
        M=rng.normal(size=(n,n));A=syrk(DD(M))+DD(np.eye(n)*1e-3);t=time.time();L=chol(A)[0];t1=time.time();R=gemm(L,L.T,A,-1.);t2=time.time();B=DD(rng.normal(size=(n,n//2)));Y=trsm(L,B);t3=time.time();R2=gemm(L,Y,B,-1.);print('n %d: chol %.2fs (%.2f G madd/s) residual %.1e ; gemm %.2fs (%.2f) ; trsm %.2fs residual %.1e'%(n,t1-t,n**3/6/(t1-t)/1e9,abs(R.d()).max()/abs(A.h).max(),t2-t1,n**3/(t2-t1)/1e9,t3-t2,abs(R2.d()).max()))
    for h1,h2 in ((.0276,.49),(.3,.4)): T=tmapL(3,LD(h1),LD(h2));n2=dict(np=np);_c=_t.index('class Leg');exec('from numpy.polynomial.legendre import legvander,leggauss\n'+_t[_c:_b],n2);t=time.time();TA=tmapD(3,1.,np.exp(h1),0.,h2);t=time.time()-t;print('tmap: difference to double %.1e , to the exact map %.1e (%.2fs)'%(float(abs(T-n2['tmap'](3,h1,h2)).max()/abs(T).max()),float(abs(T-TA.h-TA.l).max()/abs(T).max()),t))
    _q=_t.index('def restrict');exec(_t[_q:_t.index('def refine')],n2);a=restrictL(4,(.1,.5),[(.1,.3),(.3,.5)]);print('restrict: difference to double',float(abs(a-n2['restrict'](4,(.1,.5),[(.1,.3),(.3,.5)])).max()))
