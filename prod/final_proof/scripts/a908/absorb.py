"""914: puts the explicit parts of the orbit (steady wake with its blending, potential tails) into the spline coefficients.  After this the orbit is, inside the end of the mesh of each harmonic,
     psi = f(rho) sin(theta) + ka(rho) P(rho,theta) - H(rho) E(x) + tensor splines   (see rg.c ; P: potential part of the wake),   the coefficients are computed in extended precision and rounded to doubles.
   Tensor interpolation at the Greville points, all in extended precision.   usage: absorb.py WAKEFILE OUT k:FILE [k:FILE ...]   (FILE carries harmonic k ; OUT_<name>.npz)"""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a909')
import numpy as np;from numpy import longdouble as LD
from flint import arb,ctx
import geo914;from rig9 import basis,PD
from wakeorb import wake
import wake9
fl=lambda z:(lambda h:LD(h)+LD(float((z-arb(h)).mid())))(float(z.mid()));PIL=LD(3.141592653589793238462643383279502884)+0
ctx.prec=100;PIL=fl(arb.pi())
def abg(rho):
    """a, b, g of the map in extended precision"""
    o=[]
    for v in rho: _,a,b,g=geo914._series(geo914.arb_series([arb(float(v)),1]),True);o.append([fl(a[0]),fl(b[0]),fl(g[0])])
    return np.array(o,LD).T
def solve(A,B):
    """Gaussian elimination with row pivoting, extended precision"""
    A=A.copy();B=B.copy();n=len(A);bw=2*PD+2
    for i in range(n):
        e=min(n,i+bw);j=i+int(np.argmax(abs(A[i:e,i])))
        if j!=i: A[[i,j]]=A[[j,i]];B[[i,j]]=B[[j,i]]
        for l in range(i+1,e):
            if A[l,i]!=0: f=A[l,i]/A[i,i];q=min(n,i+2*bw);A[l,i:q]-=f*A[i,i:q];B[l]-=f*B[i]
    for i in range(n-1,-1,-1): q=min(n,i+2*bw);B[i]=(B[i]-A[i,i+1:q]@B[i+1:q])/A[i,i]
    return B
def full(t,p,x):
    """collocation matrix of the clamped spline basis"""
    n=len(t)-p-1;j=np.clip(np.searchsorted(t.astype(float),x.astype(float),side='right')-1,p,n-1);A=np.zeros((len(x),n),LD)
    for i,(v,q) in enumerate(zip(x,j)):
        if v>=t[q+1] and q+1<=n: v=t[q+1]
        b=basis(t,p,np.array([q]),t[q:q+1],t[q:q+1]+0,np.zeros(1)) if False else None
        N=[LD(1)];lf=[None]+[v-t[q+1-a] for a in range(1,p+1)];rt=[None]+[t[q+a]-v for a in range(1,p+1)]
        for d in range(1,p+1):
            sv=LD(0)
            for r in range(d): y=N[r]/(rt[r+1]+lf[d-r]);N[r]=sv+rt[r+1]*y;sv=lf[d-r]*y
            N.append(sv)
        A[i,q-p:q+1]=N
    return A
class WLD:
    """the explicit wake (deviation from the uniform stream), extended precision ; l_nj = Chebyshev sums with double coefficients"""
    def __init__(s,z,pot=True,lo=0,hi=99):
        s.pot=pot;s.lo=lo;s.W=wake(z);import far9;s.p0=LD(float(z['q'][0]));C=far9.lcoefs(s.W,s.p0);s.key=[k for k in C if lo<=k[0]<=hi];s.C=np.array([C[k][0] for k in s.key]).T if s.key else np.zeros((3,0),LD);s.sq=np.sqrt(LD(4)/100)
    def __call__(s,r,th):
        ze2=(np.log(r)/2,th/2);S,T=np.sqrt(r)*np.cos(th/2),np.sqrt(r)*np.sin(th/2);o=np.zeros(S.shape,LD)
        for kind,n,j,co in (s.W.H if s.pot else []):                                                          # zeta^-n (ln zeta - i pi/2)^j , zeta = s + i t
            m=np.exp(-n*ze2[0]);c,d=m*np.cos(n*ze2[1]),-m*np.sin(n*ze2[1]);a,b=ze2[0],ze2[1]-PIL/2
            for _ in range(j): c,d=c*a-d*b,c*b+d*a
            o=o+LD(co)*(c if kind=='re' else d)
        z=T/s.sq;i=z<wake9.Z;y=2*z[i]/LD(wake9.Z)-1;ln=np.log(S[i]);n_=s.C.shape[0];b1=np.zeros((len(s.key),len(y)),LD);b2=b1.copy()
        for q in range(n_-1,0,-1): b1,b2=2*y*b1-b2+s.C[q][:,None],b1
        L=y*b1-b2+s.C[0][:,None];o[i]+=sum(L[c]*S[i]**(-n)*ln**j for c,(n,j) in enumerate(s.key));i=(z<11)&(s.lo==0);o[i]-=s.p0*np.array([fl(arb(float(v)).erfc()+(arb(float(v))-(arb(float(v))+arb(float(v-LD(float(v)))))).__mul__(2/arb.pi().sqrt()*(-arb(float(v))**2).exp())) for v in z[i]],LD);return o          # l_00 = -p0 erfc(z)
def erfh(x): return np.array([fl((1+arb(float(v)).erf())/2) for v in x],LD)          # (1+erf)/2
def erfm(x): return np.array([fl(arb(float(v)).erfc()/2) for v in x],LD)             # erfc/2
JE=45                                                                      # E(x) = sum of the first JE angular splines on the mesh of 104 intervals: 1 for x < (JE-11)/104, 0 for x > JE/104
def absorb(z,k,rk,nx):
    """spline coefficients (NR, nx+PD-2 reduced unknowns; k>0: complex pair) of the explicit part of harmonic k on the mesh rk"""
    kn=np.log(rk);t=np.r_[[kn[0]]*PD,kn,[kn[-1]]*PD].astype(LD);tx=np.r_[[0]*PD,np.arange(nx+1),[nx]*PD].astype(LD)/nx;NR=len(t)-PD-1;NX=nx+PD;gr=np.array([t[i+1:i+PD+1].sum()/PD for i in range(NR)]);gr=gr.astype(float);gr[0]=kn[0];gr[-1]=kn[-1];gx=np.array([tx[i+1:i+PD+1].sum()/PD for i in range(NX)])
    if k%2==0: px=gx[1:-1];X=full(tx,PD,px)[:,1:-1]
    else: px=np.r_[LD(0),gx[2:-2],LD(1)];X=full(tx,PD,px);X=np.concatenate([X[:,:1]+X[:,1:2],X[:,2:-2],X[:,-2:-1]+X[:,-1:]],1)
    gr=gr.astype(LD);a,b,g=abg(gr);th=a[:,None]*px+b[:,None]*np.sinh(g[:,None]*px);r=np.exp(gr)[:,None]*np.ones(len(px),LD);F=[np.zeros(r.shape,LD)]
    if k==0:
        wk=geo914.Wk(z);W=[WLD(z,False,0,wk.nlow),WLD(z,False,wk.nlow+1,99)];EX=lambda x_:full(tx,PD,np.asarray(x_,LD))[:,:JE].sum(1)
        def expl(g_,th_,x_):
            """ka1 L1 + ka2 L2 + H E at the points (g_, x_)"""
            v=np.array([geo914._cut(np.array([geo914.FL(q) for q in wk.tab(geo914.arb_series([arb(float(u)),1]),True)],LD)) for u in g_]);o=v[:,15:16]*EX(x_);r_=np.exp(g_)[:,None]*np.ones(len(x_),LD)
            for p in range(2): i=v[:,5+5*p]>0;o[i]+=v[i,5+5*p][:,None]*W[p](r_[i],th_[i])
            return o
        F[0]=expl(gr,th,px)
    else:
        F=[np.zeros(r.shape,LD),np.zeros(r.shape,LD)]
        for a_,n,c,rm,be in zip(z['tk'],z['tn'],z['tc'],z['trm'],z['tbe']):
            if int(a_)==k: l=gr-np.log(LD(float(rm)));B=(erfh(float(be)*l)*np.exp(-int(n)*l))[:,None]*(np.cos(int(n)*th) if k%2 else np.sin(int(n)*th));F[0]+=B*LD(complex(c).real)*np.sqrt(LD(2));F[1]-=B*LD(complex(c).imag)*np.sqrt(LD(2))       # psi_k = (a - i b)/sqrt 2
    RM=full(t,PD,gr);out=[solve(X,solve(RM,f).T).T for f in F]
    for o_ in out:
        assert abs(o_[:2]).max()<1e-13,abs(o_[:2]).max()
        o_[:2]=0
    # check at the mid points of the cells
    mr=((kn[1:]+kn[:-1])/2).astype(LD);mx=((np.arange(nx)+LD(1)/2)/nx);a,b,g=abg(mr);th=a[:,None]*mx+b[:,None]*np.sinh(g[:,None]*mx);r=np.exp(mr)[:,None]*np.ones(nx,LD);A=full(t,PD,mr);XX=full(tx,PD,mx);XX=XX[:,1:-1] if k%2==0 else np.concatenate([XX[:,:1]+XX[:,1:2],XX[:,2:-2],XX[:,-2:-1]+XX[:,-1:]],1);v=A@out[0]@XX.T
    if k==0: e=expl(mr,th,mx)
    else: e=sum((erfh(float(be)*(mr-np.log(LD(float(rm)))))*np.exp(-int(n)*(mr-np.log(LD(float(rm))))))[:,None]*(np.cos(int(n)*th) if k%2 else np.sin(int(n)*th))*LD(complex(c).real)*np.sqrt(LD(2)) for a_,n,c,rm,be in zip(z['tk'],z['tn'],z['tc'],z['trm'],z['tbe']) if int(a_)==k)
    d=abs(v-e).astype(float);R_=r[:,0].astype(float);print('   error by radius: '+' '.join('%g:%.0e'%(lo,d[(R_>=lo)&(R_<hi)].max()) for lo,hi in zip((1,5,20,50,100,200,300,400,600,1000,2000,4000),(5,20,50,100,200,300,400,600,1000,2000,4000,1e9)) if ((R_>=lo)&(R_<hi)).any()));j=np.unravel_index(d.argmax(),d.shape);print('harmonic %d: explicit part (largest value %.3g) in the splines, error at the mid points %.1e (at r=%.0f, theta=%.3f)'%(k,abs(e).max(),d.max(),r[j],th[j]),flush=True);return out
if __name__=='__main__':
    z=dict(np.load(sys.argv[1]));OUT=sys.argv[2];FF={}
    for a in sys.argv[3:]: k,f=a.split(':');FF.setdefault(f,[]).append(int(k))
    for f,ks in FF.items():
        q=dict(np.load(f));c=q['c'][0].astype(LD)
        for k in ks:
            if k==0:                                                                 # harmonic 0: own file with 104 angular intervals
                o=absorb(z,0,q['rk'],104);np.savez(OUT+'_wake0.npz',c=o[0][None,:,:,None].astype(float),w=np.zeros(1),rk=q['rk'],nxi=104,PD=PD,KH=0,rc=-1.);print('saved',OUT+'_wake0.npz');continue
            o=absorb(z,k,q['rk'],int(q['nxi']));kl=[0] if k==0 else [2*k-1,2*k]
            for a,v in zip(kl,o): c[:,:,a]+=v
        q['c']=c[None].astype(float);g=OUT+'_'+os.path.basename(f);np.savez(g,**q);print('saved',g)
