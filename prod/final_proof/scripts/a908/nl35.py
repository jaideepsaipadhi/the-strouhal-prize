"""908: the quadratic term on the explicit part, exactly: b_XX = max_{|c|=1} | N(Xc,Xc) |_{Z'},  N(w,d) = om_w z^ x w + d dw/dtau,  X c = sum c_i beta_i^(1/2)(x_i, dOm_i), whole exterior 1<r<RM, corrected certificates.
 Works in the ND leading singular directions of X.   usage: nl35.py ND      env g6 + ORB BASE CORR RM HS HMAX NXI ; KT = highest test harmonic"""
import sys;ND=int(sys.argv[1]);sys.argv=sys.argv[:1]
exec(open('certfields.py').read());KXN=int(os.environ.get('KXN','4'));KZ=KT;KX=8
t0=time.time();A=[]
for i in range(n): x=cert(i)[:,:KXN+1]*be[i];A.append(x.astype(np.complex64))
KX=KXN;Gm=np.zeros((n,n));wq=2*G.dA.astype(np.float32);hw=np.r_[1.,2*np.ones(KX)];d0=dOm*be;log('fields %.0fs, %.2f GB'%(time.time()-t0,sum(a.nbytes for a in A)/1e9))
# metric for choosing directions: |u|^2 weighted by |u|^2 of the L4-maximiser is not known yet: use L2 (k!=0) plus weighted L2 (k=0)
for i in range(n):
    for j in range(i+1): Gm[i,j]=Gm[j,i]=sum(hw[k]*float(((A[i][0,k].conj()*A[j][0,k]+A[i][1,k].conj()*A[j][1,k]).real*wq*(1 if k else 1/np.maximum(G.r,1))).sum(dtype=np.float64)) for k in range(KX+1))
w_,V=np.linalg.eigh(Gm);w_,V=w_[::-1],V[:,::-1];log('singular values of X (L2, k=0 weighted 1/r): '+' '.join('%.0f'%v for v in np.sqrt(np.maximum(w_,0))[:12]));Vn=V[:,:ND];d=d0@Vn
Y=[sum(Vn[i,j]*A[i] for i in range(n)) for j in range(ND)];del A
# time-domain products
NT=16;tau=2*np.pi*np.arange(NT)/NT
fac=[];STRONG=int(os.environ.get('STRONG','0'))                                # STRONG=1: test norm of strongnorm.py
if STRONG: from strongnorm import Strong;SN=Strong(G,PD,NQ)
for k in range(KZ+1):
    if STRONG: kl,A_=SN.mat(k)
    else: kl,K_,M_=lowmats(G,k,[k]);A_=2*(ETA*K_+(C0 if k else 0)*M_)
    a=2*G.nx;N_=(G.NRk[k]-2)*G.nx;ab=A_[:,a:N_].copy()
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
