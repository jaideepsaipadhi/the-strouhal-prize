"""917: a positive supersolution for the harmonics |k| >= 6.   For all f in H^1 of the exterior with f = 0 on r = 1:
     int eta nu |grad f|^2 + c0 f^2  >=  L int w f^2 ,   w = Sm + So + S2/3 + S3/5 + S4/10 + S5/10 + S6   (cellwise bounds of max |S| and of the parts of S~ that couple |k| <= 5 to |k| >= 6, oscb.py, w917.py)
 follows from a function h > 0 with  - eta nu Lap h + (c0 - L w) h >= 0  (Lemma: put f = h g).   h = min(h1, H) , h1 a tensor cubic spline in (rho, theta) on 1 < r < R1, H a constant ; H is a supersolution where c0 >= L w , that is for r > r1.
 The inequality for h1 is checked with Bernstein coefficients on every grid cell.
 usage: barta6.py L flow1.npz ...      prints the smallest value of  [ - eta nu Lap h1 + (c0 - L w) h1 ] r^2  over the cells (must be > 0) and the data of the min"""
import sys;import numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sla
from scipy.interpolate import BSpline,make_interp_spline,PPoly
L=float(sys.argv[1]);zs=[np.load(f) for f in sys.argv[2:]];nm=zs[0]['names'].item().split();c=np.concatenate([z['t'] for z in zs]);en=.3*.04;Om=.3831607264698;gam=lambda k:min(.022*k,.7)*min(max((k-2)/4,0),1);c0=float(__import__("os").environ.get("C0X",.002+.04*gam(6)*6*Om));R1=20.;nr,nt=240,200
rho=np.linspace(0,np.log(R1),nr+1);th=np.linspace(0,np.pi,nt+1);r=np.exp(rho);hr,ht=rho[1],th[1];w=np.zeros((nr,nt));v=sum(c[:,nm.index(q)]*w_ for q,w_ in (('Sm',1.),('So',1.),('S2',1/3.),('S3',.2),('S4',.1),('S5',.1),('S6',1.)))
for q,s in zip(c,v):                                                                          # largest value over the cells of oscb.py that touch a grid cell
    i0,i1=np.searchsorted(r,q[0]*(1+1e-12),'right')-1,np.searchsorted(r,q[1]*(1-1e-12),'left');j0,j1=np.searchsorted(th,q[2]+1e-12,'right')-1,np.searchsorted(th,q[3]-1e-12,'left')
    if i0<nr: w[max(i0,0):min(i1,nr),max(j0,0):min(j1,nt)]=np.maximum(w[max(i0,0):min(i1,nr),max(j0,0):min(j1,nt)],s)
assert (w>0).all();rb=r[1:,None];pot=c0-L*w;P=np.where(pot>0,r[:-1,None]**2,rb**2)*pot                                     # r^2 (c0 - L w), worst value on the cell
# finite differences on the nodes, with a smooth function below the potential (smallest value over +-4 cells, then averaged)
from scipy.ndimage import minimum_filter,convolve1d
Ps=minimum_filter(P,9,mode='nearest')
for _ in range(10): Ps=convolve1d(convolve1d(Ps,[.25,.5,.25],0,mode='nearest'),[.25,.5,.25],1,mode='nearest')
Pn=np.pad(Ps,1,mode='edge');Pn=.25*(Pn[:-1,:-1]+Pn[1:,:-1]+Pn[:-1,1:]+Pn[1:,1:]);N=(nr+1)*(nt+1);ix=np.arange(N).reshape(nr+1,nt+1);src=float(sys.argv[0].endswith('x') or .02)*c0*np.repeat((r**2)[:,None],nt+1,1)
D=np.full((nr+1,nt+1),0.)+Pn+2*en/hr**2+2*en/ht**2;I=[ix[1:-1].ravel()];J=[ix[1:-1].ravel()];V=[D[1:-1].ravel()]
for d in (-1,1): I.append(ix[1:-1].ravel());J.append(ix[1+d:nr+d].ravel());V.append(np.full((nr-1)*(nt+1),-en/hr**2))
jl,jr=np.abs(np.arange(nt+1)-1),nt-np.abs(nt-(np.arange(nt+1)+1))
for q in (jl,jr): I.append(ix[1:-1].ravel());J.append(ix[1:-1][:,q].ravel());V.append(np.full((nr-1)*(nt+1),-en/ht**2))
b=src.copy();b[0]=.03;b[-1]=float(6.);I+=[ix[0],ix[-1]];J+=[ix[0],ix[-1]];V+=[np.ones(nt+1),np.ones(nt+1)]
K=sp.csc_matrix((np.concatenate(V),(np.concatenate(I),np.concatenate(J))),(N,N));h=sla.spsolve(K,b.ravel()).reshape(nr+1,nt+1);print('nodes: h between %.3g and %.3g'%(h.min(),h.max()))
# tensor cubic spline through the nodes (even at theta = 0, pi) ; piecewise polynomials in Bernstein form
s1=make_interp_spline(th,h.T,k=3,bc_type=([(1,np.zeros(nr+1))],[(1,np.zeros(nr+1))]));s2=make_interp_spline(rho,s1.c.T,k=3)
def pieces(s,x):
    """coefficients (4, pieces, ...) of the powers of t in [0,1] on every grid cell (all knots of s lie on the grid): Taylor coefficients at the left ends, taken from the right"""
    h_=np.diff(x);f=(1,1,2,6);return np.stack([(s.derivative(q)(x[:-1]) if q else s(x[:-1])).T*h_**q/f[q] for q in range(4)]).transpose((0,-1)+tuple(range(1,1+s.c.ndim-1)))
A=pieces(s2,rho);B=pieces(BSpline(s1.t,np.eye(s1.c.shape[0]),3),th);C=np.einsum('pia,qja->pqij',A,B)                          # h1 = sum C[p,q,i,j] t^p u^q
from math import comb
M=np.array([[comb(i,p)/comb(3,p) if p<=i else 0. for p in range(4)] for i in range(4)]);bern=lambda C:np.einsum('ap,bq,pqij->abij',M,M,C)       # powers -> Bernstein coefficients (degree 3)
dd=np.zeros((4,4));dd[0,2]=2.;dd[1,3]=6.;Lh=np.einsum('sp,pqij->sqij',dd,C)/hr**2+np.einsum('sq,pqij->psij',dd,C)/ht**2;F=bern(-en*Lh+P[None,None]*C);bh=bern(C);inner=bh.max((0,1))                         # on cells where h1 > H everywhere the min is H
r1=max(r[1:][(pot<0).any(1)]);H=1.05*bh.max((0,1))[r[:-1]<r1*1.0001].max();need=bh.min((0,1))<H;print('L %g: constant H = %.3g is a supersolution for r > %.3f ; h1 > H on r = %.3g: %s'%(L,H,r1,R1,bool((bh.min((0,1))[-1]>H).all())))
print('smallest Bernstein coefficient of h1: %.3g ; of the inequality (cells where h1 < H somewhere), relative to r^2 c0 h: %.3g  -> %s'%(bh.min(),(F/(rb**2*c0*np.maximum(bh.max((0,1)),1e-9)))[:,:,need].min(),'HOLDS' if F[:,:,need].min()>0 and bh.min()>0 else 'fails'))
if __import__('os').environ.get('DBG'):
    Q=(F/(rb**2*c0*np.maximum(bh.max((0,1)),1e-9))).min((0,1));Q=np.where(need,Q,9);
    for q in np.argsort(Q.ravel())[:400:40]: i,j=divmod(q,nt);print('r=%.3f th=%.3f  value %.3g  P %.3g neighbours %s  h %.3g'%(r[i],th[j],Q[i,j],P[i,j],np.round(P[max(i-1,0):i+2,max(j-1,0):j+2].ravel(),3),h[i,j]))
