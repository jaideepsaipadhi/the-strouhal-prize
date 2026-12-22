"""858 (rewritten 889): exact-mean A22 (outer rows) and A12 (inner rows) for ALL outer columns, harmonic KK, by distance-2-coloured probing of J0."""
import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,time,scipy.sparse as sp,gal_jac as GJ
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);C=R.C;K,M,n=R.K,R.M,R.n;nm=2*M+1
c,Om=gc.unpack_x(x,S);c0=np.zeros_like(c);c0[K]=c[K];KK=int(os.environ.get('KK','1'))
rows,cols,vals=[],[],[];off=0
for j,Wj in enumerate(R.W):
    mi,ci=np.nonzero(np.abs(Wj)>0);rows.append(mi*n+j);cols.append(off+ci);vals.append(Wj[mi,ci]);off+=Wj.shape[1]
Wm=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(nm*n,off)).tocsc()
ci_=np.concatenate([np.full(Wj.shape[1],bool(b_)) for Wj,b_ in zip(R.W,R.isband)]);ii,oo=np.nonzero(ci_)[0],np.nonzero(~ci_)[0]
ri=np.asarray(abs(Wm[:,ii].tocsc()).argmax(0)).ravel();WoH=Wm[:,oo].conj().T.tocsr()
cdof=np.concatenate([np.full(Wj.shape[1],j) for j,Wj in enumerate(R.W)]);idof=cdof[ii];odof=cdof[oo]
b=C.basis;sup=[set() for _ in range(n)]
for e,(a,bb) in enumerate(b.elems):
    rr=np.linspace(a,bb,7)[1:-1];V=np.abs(np.asarray(b.eval(rr,0))).max(0)+np.abs(np.asarray(b.eval(rr,1))).max(0)
    for jj in np.nonzero(V>1e-14)[0]: sup[jj].add(e)
nb=[{j2 for j2 in range(n) if sup[j]&sup[j2]} for j in range(n)]
idofs=sorted(set(odof));col={}
for j in idofs:
    bad={col[j2] for jr in nb[j] for j2 in nb[jr] if j2 in col};col[j]=min(set(range(n+1))-bad)
ncol=max(col.values())+1;loc={j:np.nonzero(odof==j)[0] for j in idofs};T=max(len(v) for v in loc.values())
PART,NPART=int(os.environ.get('PART',0)),int(os.environ.get('NPART',1));print('outer dofs',len(idofs),'colours',ncol,'T',T,flush=True)
dt=[('r','<i4'),('c','<i4'),('v','<c8')];f11=open('/tmp/gam/probe/A12_k%d_p%d.bin'%(KK,PART),'ab');f21=open('/tmp/gam/probe/A22_k%d_p%d.bin'%(KK,PART),'ab');t0=time.time();p=0;idx=0
PG='/tmp/gam/probe/A22_k%d_p%d.prog'%(KK,PART);done=-1
if os.path.exists(PG):
    done,o1,o2=map(int,open(PG).read().split());f11.truncate(o1);f21.truncate(o2);f11.seek(0,2);f21.seek(0,2);print('resume after idx',done,flush=True)
else: f11.truncate(0);f21.truncate(0)

for cc in range(ncol):
  dj=[j for j in idofs if col[j]==cc]
  for t in range(T):
    owners=[(j,loc[j][t]) for j in dj if t<len(loc[j])]
    if not owners: continue
    idx+=1
    if idx%NPART!=PART: continue
    if idx<=done: continue
    v=np.zeros(len(oo),complex);own=np.full(n,-1)
    for j,oc in owners:
        v[oc]=1.0
        for jr in nb[j]: own[jr]=oc
    full=np.zeros(off,complex);full[oo]=v;dc=np.zeros((2*K+1,nm,n),complex);dc[K+KK]=(Wm@full).reshape(nm,n)
    Rk=GJ.jac_array(C,c0,Om,dc,real=False)[K+KK].reshape(nm*n)
    r1=Rk[ri];o1=own[idof];m1=(o1>=0)&(np.abs(r1)>0);a=np.empty(int(m1.sum()),dtype=dt);a['r']=np.nonzero(m1)[0];a['c']=o1[m1];a['v']=r1[m1];a.tofile(f11);f11.flush()
    r2=WoH@Rk;o2=own[odof];m2=(o2>=0)&(np.abs(r2)>0);a=np.empty(int(m2.sum()),dtype=dt);a['r']=np.nonzero(m2)[0];a['c']=o2[m2];a['v']=r2[m2];a.tofile(f21);f21.flush()
    p+=1;open(PG+'.t','w').write('%d %d %d'%(idx,f11.tell(),f21.tell()));os.replace(PG+'.t',PG)
    if p%100==0: print('probe %d %.0fs'%(p,time.time()-t0),flush=True)
np.save('/tmp/gam/probe/A22meta.npy',np.array([len(ii),len(oo)]));print('done',flush=True)
