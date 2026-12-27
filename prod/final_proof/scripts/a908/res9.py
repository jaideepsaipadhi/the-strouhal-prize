"""912: dual norm of the residual F(ubar) of the orbit of orb9.py (explicit base + spline files), harmonic by harmonic, on test spaces of any degree and mesh.
 usage: res9.py KSET nxi hs       env as for orb9.py: WAKE OTH (all files of the orbit) KXO, mesh R0 RM HMAX GROW GEO, PD NQ ; STRONG=1: norm of 911, 0: eta nu |grad z|^2 + C0 |z~|^2 ; ED = ring edges"""
import sys,os;_a=sys.argv[1:];sys.argv=['orb9.py',_a[0],_a[1],_a[2],'0','/dev/null'];os.environ.setdefault('KB','1');_ev=os.environ.pop('EPS',None);exec(open('orb9.py').read().split("if __name__=='__main__':\n    Q0=")[0])
from scipy.linalg import cholesky_banded,cho_solve_banded
from scipy.linalg.blas import dsbmv
from outres2 import lowmats
ETA_,C0_=.3,.002;STRONG=int(os.environ.get('STRONG','1'));Q0=np.load(os.environ['WAKE'])['q'].astype(float);t1=time.time();d=np.zeros((G.NR,nx,2*KC+1));JB=None
F,_,_,O=allrows(d,0.,[Q0]);JB=None;ED=[float(v) for v in os.environ.get('ED','1,3,10,20,30,44,60,80,100,150,200,300,450,700,1000,2200,10000').split(',')];ED=[v for v in ED if v<rk[-1]]+[rk[-1]*1.01];rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(2,G.NR-2)]));log('degree %d, %d lines x %d, nodes %d x %d ; Om %.13g ; rows (%.0fs)'%(PD,G.NR,nx,*G.th.shape,O,time.time()-t1))
if _ev: os.environ['EPS']=_ev                                                      # EPS means the multiplier of 909 for the test norm, not the table of gform.py
if STRONG: from strongnorm import Strong,bandmul;SN=Strong(G,PD,NQ)
tot=0.
for k in KS:
    if STRONG: kl,A=SN.mat(k)
    else: kl,K_,M_=lowmats(G,k,[k]);A=2*(ETA_*K_+(C0_ if k else 0)*M_);del K_,M_
    q=F[:,:,ci[0][0]].astype(complex) if k==0 else (F[:,:,ci[k][0]]-1j*F[:,:,ci[k][1]])/2**.5;q=q.ravel();a=2*nx;N_=(G.NR-2)*nx;ab=A[:,a:N_].copy()
    for i in range(1,kl+1): ab[i,N_-a-i:]=0
    L=cholesky_banded(ab,lower=True,overwrite_ab=True,check_finite=False);r_=q[a:N_];s=cho_solve_banded((L,True),r_,check_finite=False);e=(r_.conj()*s).real*(2 if k else 1);sw=0.
    if k%2:
        e_=np.zeros(A.shape[1]);e_[:a]=1.;h=bandmul(kl,A,e_) if STRONG else dsbmv(kl,1.,np.asfortranarray(A),e_,lower=1);hi=h[a:N_];y=cho_solve_banded((L,True),hi,check_finite=False);sw=2*abs(q[:a].sum()-y.conj()@r_)**2/(h[:a].sum()-hi.conj()@y).real
    er=e.reshape(-1,nx).sum(1);tot+=e.sum()+sw;log('k=%2d: %.2e ; swirl %.1e ; by r '%(k,(e.sum()+sw)**.5,sw**.5)+' '.join('%g:%.1e'%(p,max(er[(rl>=p)&(rl<t)].sum(),0)**.5) for p,t in zip(ED,ED[1:])));del A,ab,L
log('|F(ubar)| on this test space: %.3e  (%.0fs)'%(tot**.5,time.time()-t1))
