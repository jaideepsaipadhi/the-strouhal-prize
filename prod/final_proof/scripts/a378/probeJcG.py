"""866: Galerkin coarse operator J_c = Q_c^T J Q_c on a coarse reduced basis (M_in 24, n 16, m0 8, ORTH_BLOCKS),
restricted to harmonics k <= 2, FULL k-coupled J at the orbit. Coloured probing (radial distance-2)."""
import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN',RED_ORTH_BLOCKS='1'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,time,gal_fourier as gf
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R2=Reduced(S,r_d=8.0,M_in=24,n=16,s=1.2,m0=8,log=lambda m:None);K,M,n=R2.K,R2.M,R2.n
y2=R2.red(x)
import h1gram;H2=h1gram.H1Gram(R2)
def JG(v):
    xf_=gj.jac_action(R2.full(y2),R2.full(v),S);X=gf.pack(R2.C.zone.unpack(np.asarray(xf_[:-1],float)),-1);return R2._proj(H2.Gx(X),xf_[-1])
import gal_jac as gj
rowk=np.full(R2.nS,-1)
for k in range(K+1):
    cc=np.zeros((2*K+1,2*M+1,1),complex);cc[K+k]=1+1j;cc[K-k]=1-1j
    p=gf.pack(gf.P_S(gf.make_real(cc),-1),-1)[:,0];rowk[(np.abs(p)>0)&(rowk<0)]=k
off=np.concatenate([[0],np.cumsum(R2.dims)]);colk=np.full(R2.N-1,-1);coldof=np.zeros(R2.N-1,int)
for j,Q in enumerate(R2.Q):
    for t in range(Q.shape[1]):
        ks=np.unique(rowk[np.abs(Q[:,t])>1e-14]);colk[off[j]+t]=ks.max() if len(ks)==1 else 99;coldof[off[j]+t]=j
print('columns with mixed k:',(colk==99).sum(),flush=True)
KC=int(os.environ.get('KC',2));cidx=np.nonzero((colk>=0)&(colk<=KC))[0];pos=np.full(R2.N,-1);pos[cidx]=np.arange(len(cidx))
print('coarse dim',len(cidx),flush=True);np.save('/tmp/gam/JcG/cidx.npy',cidx)
b=R2.C.basis;sup=[set() for _ in range(n)]
for e,(a,bb) in enumerate(b.elems):
    rr=np.linspace(a,bb,7)[1:-1];V=np.abs(np.asarray(b.eval(rr,0))).max(0)+np.abs(np.asarray(b.eval(rr,1))).max(0)
    for jj in np.nonzero(V>1e-14)[0]: sup[jj].add(e)
nb1=[{j2 for j2 in range(n) if sup[j]&sup[j2]} for j in range(n)];nb=[set().union(*[nb1[a] for a in nb1[j]]) for j in range(n)]
col={}
for j in range(n):
    bad={col[j2] for jr in nb[j] for j2 in nb[jr] if j2 in col};col[j]=min(set(range(n+1))-bad)
ncol=max(col.values())+1;loc={j:cidx[coldof[cidx]==j] for j in range(n)};T=max(len(v) for v in loc.values())
PART,NPART=int(os.environ.get('PART',0)),int(os.environ.get('NPART',1));print('colours',ncol,'T',T,flush=True)
rdof=coldof[cidx];fh=open('/tmp/gam/JcG/p%d.bin'%PART,'ab');dt=[('r','<i4'),('c','<i4'),('v','<f8')];t0=time.time();p=0;idx=0
for cc in range(ncol):
  dj=[j for j in range(n) if col[j]==cc]
  for t in range(T):
    owners=[(j,loc[j][t]) for j in dj if t<len(loc[j])]
    if not owners: continue
    idx+=1
    if idx%NPART!=PART: continue
    v=np.zeros(R2.N);own=np.full(n,-1)
    for j,oc in owners:
        v[oc]=1.0
        for jr in nb[j]: own[jr]=pos[oc]
    out=JG(v)[cidx];oc=own[rdof];mk=(oc>=0)&(out!=0)
    a=np.empty(int(mk.sum()),dtype=dt);a['r']=np.nonzero(mk)[0];a['c']=oc[mk];a['v']=out[mk];a.tofile(fh);fh.flush();p+=1
    if p%100==0: print('probe %d %.0fs'%(p,time.time()-t0),flush=True)
print('done',flush=True)
