"""908: the quadratic term on the explicit part, exactly: b_XX = max_{|c|=1} | N(Xc,Xc) |_{Z'},  N(w,d) = om_w z^ x w + d dw/dtau, X c = sum c_i beta_i^(1/2)(x_i, dOm_i), whole exterior 1<r<RM.
 Spline test space from the cylinder outwards (all test fields no-slip); works in the leading singular directions of X (L4-relevant ones), remainder reported.
 usage: nl.py NDIR [certificate list file]      env g1 (SPEC unset), PD=5 NQ=6 RMAX"""
import sys,os;ND=int(sys.argv[1]);sys.path.insert(0,'../a894');sys.path.insert(0,'.');os.environ['PD']='5';os.environ['NQ']='6'
from common import *
import osg2
from osg2 import *
from outres2 import lowmats
from scipy.linalg import cholesky_banded,cho_solve_banded
import osg as osg1                                                                 # the certificates' outer part lives on the first solver's grid (tag a)
log=lambda *a:print(*a,flush=True);nu=.04;ETA,C0=.3,.002;RM=float(os.environ.get('RM','900'));KZ=6;KX=3
X=[1,1.5,2.5,4,10,20,48,100,200,400,900];Hh=[.12,.14,.25,.4,.6,.8,.9,1.1,1.5,2.4,4.5];r=[1.]
while r[-1]<RM: r.append(r[-1]+np.interp(r[-1],X,Hh))
rk=np.array(r);G=Outer(rk,[len(rk)-1]*(KZ+1),nxi=36,c0=2.8,Om=.38316,log=log);nq,ns=G.th.shape;R=G.r[:,0];log('grid %d lines x %d, nodes %d x %d'%(G.NR,G.nx,nq,ns))
b=np.load('/tmp/w908/base_a.npz');Ga=osg1.Outer(b['rk'],[int(x) for x in b['nend']],nxi=int(b['nxi']),c0=float(b['c0']),Om=float(b['Om']),log=lambda *a:0)
# list of certificates: interior files, outer vectors, betas
CF=np.load(sys.argv[2] if len(sys.argv)>2 else '/tmp/w908/cert_list.npz',allow_pickle=True);files=[str(f) for f in CF['files']];XO=CF['X'];be=np.sqrt(CF['beta']);dO=CF['dOm'];n=len(files);C1=gc._core_for(SPEC0%1);M=C1.M;m=np.arange(-M,M+1);ni=int((R<48).sum());keep=abs(m)<=120
geo=(G.geo(G.rho,G.xi)[2:]);tx,txx,tr,trx,trr=geo;t_=1/tx
EIN=[np.asarray(C1.basis.eval(R[:ni],d)) for d in range(3)];ex=[np.exp(1j*np.outer(m[keep],G.th[j])) for j in range(ni)]
def fields(i):
    """u_r,u_t,om of x_i at the nodes, harmonics 0..KX"""
    o=np.zeros((3,KX+1,nq,ns),np.complex64);c=np.load(files[i])['c'];K=(c.shape[0]-1)//2
    for k in range(KX+1):
        P=[(c[K+k]@e.T)[keep] for e in EIN];rr=R[:ni];mm=m[keep][:,None];f=(1j*mm*P[0]/rr,-P[1],-(P[2]+P[1]/rr-(mm/rr)**2*P[0]))
        for j in range(ni):
            for a in range(3): o[a,k,j]=f[a][:,j]@ex[j]
        F=Ga.full(k,Ga.get(XO[i],k));p=5;S=BSpline(Ga.t,F,p);rho=G.rho[ni:];D={}
        for d1 in range(3):
            Sx=BSpline(Ga.tx,(S.derivative(d1) if d1 else S)(rho).T,p)
            for d2 in range(3-d1): D[d1,d2]=(Sx.derivative(d2) if d2 else Sx)(G.xi).T
        T_,q1,q2,q3,q4=t_[ni:],tr[ni:],txx[ni:],trx[ni:],trr[ni:];ro=G.r[ni:];pt=T_*D[0,1];pr=D[1,0]-q1*pt;o[0,k,ni:]=pt/ro;o[1,k,ni:]=-pr/ro;o[2,k,ni:]=-(D[2,0]-2*q1*T_*D[1,1]+(1+q1**2)*T_**2*D[0,2]+(-(1+q1**2)*T_**3*q2+(2*q1*T_*q3-q4)*T_)*D[0,1])/ro**2
    return o
t0=time.time();A=[];Gm=np.zeros((n,n));wq=2*G.dA.astype(np.float32);hw=np.r_[1.,2*np.ones(KX)]
for i in range(n): A.append(be[i]*fields(i))
log('fields %.0fs, %.2f GB'%(time.time()-t0,sum(a.nbytes for a in A)/1e9))
# metric for choosing directions: |u|^2 weighted by |u|^2 of the L4-maximiser is not known yet: use L2 (k!=0) plus weighted L2 (k=0)
for i in range(n):
    for j in range(i+1): Gm[i,j]=Gm[j,i]=sum(hw[k]*float(((A[i][0,k].conj()*A[j][0,k]+A[i][1,k].conj()*A[j][1,k]).real*wq*(1 if k else 1/np.maximum(G.r,1))).sum(dtype=np.float64)) for k in range(KX+1))
w_,V=np.linalg.eigh(Gm);w_,V=w_[::-1],V[:,::-1];log('singular values of X (L2, k=0 weighted 1/r): '+' '.join('%.0f'%v for v in np.sqrt(np.maximum(w_,0))[:12]));Vn=V[:,:ND];d=dO*be@Vn
Y=[sum(Vn[i,j]*A[i] for i in range(n)) for j in range(ND)];del A
# time-domain products
NT=16;tau=2*np.pi*np.arange(NT)/NT
fac=[]
for k in range(KZ+1):
    kl,K_,M_=lowmats(G,k,[k]);a=2*G.nx;N_=(G.NRk[k]-2)*G.nx;ab=(2*(ETA*K_+(C0 if k else 0)*M_))[:,a:N_].copy()
    for q in range(1,kl+1): ab[q,N_-a-q:]=0
    fac.append(cholesky_banded(ab,lower=True,overwrite_ab=True,check_finite=False))
log('metric factors %.0fs'%(time.time()-t0))
def rows(i,j):
    """symmetrised N_ij rows, harmonics 0..KZ"""
    fr=np.zeros((KZ+1,nq,ns),complex);ft=fr.copy();g=lambda f,k:(f[k] if k>=0 else np.conj(f[-k]))
    for (p,q) in (((i,j),(j,i)) if i!=j else ((i,i),)):
        for k in range(KZ+1):
            for l in range(-KX,KX+1):
                h=k-l
                if abs(h)>KX: continue
                w=g(Y[p][2],l);fr[k]-=w*g(Y[q][1],h);ft[k]+=w*g(Y[q][0],h)
            if 0<k<=KX: fr[k]+=d[p]*1j*k*Y[q][0,k];ft[k]+=d[p]*1j*k*Y[q][1,k]
    if i!=j: fr*=.5;ft*=.5
    return [G.adj(k,fr[k]*G.dA*2,ft[k]*G.dA*2,0*fr[k]).ravel()[2*G.nx:(G.NRk[k]-2)*G.nx] for k in range(KZ+1)]
prs=[(i,j) for i in range(ND) for j in range(i+1)];RR=[rows(i,j) for i,j in prs];SS=[[cho_solve_banded((fac[k],True),q[k],check_finite=False) for k in range(KZ+1)] for q in RR];GG=np.array([[sum((1. if k==0 else 2.)*np.vdot(a[k],s[k]).real for k in range(KZ+1)) for s in SS] for a in RR]);log('%d pairs %.0fs'%(len(prs),time.time()-t0))
mult=np.array([1. if i==j else 2. for i,j in prs]);II=np.array([p[0] for p in prs]);JJ=np.array([p[1] for p in prs])
def val(c): q=mult*c[II]*c[JJ];return float(q@GG@q)**.5
best=0;rng=np.random.default_rng(0)
from scipy.optimize import minimize
for s in range(40):
    c=rng.normal(size=ND) if s else np.eye(ND)[0];res=minimize(lambda x:-val(x/np.linalg.norm(x)),c,method='BFGS',options=dict(maxiter=200));v=-res.fun
    if v>best: best,cb=v,res.x/np.linalg.norm(res.x)
print('b_XX = max |N(Xc,Xc)|_Z\' over the %d leading directions: %.3e   at c = '%(ND,best)+' '.join('%.2f'%v for v in cb));print('single directions: '+' '.join('%.1e'%val(np.eye(ND)[i]) for i in range(min(ND,8))));print('dOm of the leading directions',d[:8].round(2));e=[sum((1. if k==0 else 2.)*np.vdot(sum(mult[p]*cb[II[p]]*cb[JJ[p]]*RR[p][k] for p in range(len(prs))),sum(mult[p]*cb[II[p]]*cb[JJ[p]]*SS[p][k] for p in range(len(prs)))).real for k in [k]) for k in range(KZ+1)];print('share of the maximum by harmonic 0..%d: '%KZ+' '.join('%.2f'%(v/best**2) for v in e))
