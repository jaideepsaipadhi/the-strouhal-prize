"""865: harmonic-coupling blocks C^(j), j = +-1, +-2, in the reduced basis, by coloured probing:
base = c_j only (j in {+-1,+-2}); input at harmonic 0; outputs at harmonics j are pure coupling (k-independent)."""
import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,time,scipy.sparse as sp,gal_jac as GJ
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);C=R.C;K,M,n=R.K,R.M,R.n;nm=2*M+1
c,Om=gc.unpack_x(x,S);cb=np.zeros_like(c)
JS=[1,2,-1,-2]
for j in JS: cb[K+j]=c[K+j]
rows,cols,vals=[],[],[];off=0
for j,Wj in enumerate(R.W):
    mi,ci=np.nonzero(np.abs(Wj)>0);rows.append(mi*n+j);cols.append(off+ci);vals.append(Wj[mi,ci]);off+=Wj.shape[1]
Wm=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(nm*n,off)).tocsc()
ci_=np.concatenate([np.full(Wj.shape[1],bool(b_)) for Wj,b_ in zip(R.W,R.isband)]);ii,oo=np.nonzero(ci_)[0],np.nonzero(~ci_)[0]
ri=np.asarray(abs(Wm[:,ii].tocsc()).argmax(0)).ravel();WoH=Wm[:,oo].conj().T.tocsr()
cdof=np.concatenate([np.full(Wj.shape[1],j) for j,Wj in enumerate(R.W)])        # radial dof of every reduced column
# reduced row index -> (block order = ii then oo, as in pc_apply's split) ; row dof
rdof=np.r_[ri%n, cdof[oo]]
b=C.basis;sup=[set() for _ in range(n)]
for e,(a,bb) in enumerate(b.elems):
    rr=np.linspace(a,bb,7)[1:-1];V=np.abs(np.asarray(b.eval(rr,0))).max(0)+np.abs(np.asarray(b.eval(rr,1))).max(0)
    for jj in np.nonzero(V>1e-14)[0]: sup[jj].add(e)
nb=[{j2 for j2 in range(n) if sup[j]&sup[j2]} for j in range(n)]
col={}
for j in range(n):
    bad={col[j2] for jr in nb[j] for j2 in nb[jr] if j2 in col};col[j]=min(set(range(n+1))-bad)
ncol=max(col.values())+1;loc={j:np.nonzero(cdof==j)[0] for j in range(n)};T=max(len(v) for v in loc.values())
PART,NPART=int(os.environ.get('PART',0)),int(os.environ.get('NPART',1))
print('colours',ncol,'max cols/dof',T,'probes <=',ncol*T,flush=True)
fh={j:open('/tmp/gam/probeC/C%+d_p%d.bin'%(j,PART),'ab') for j in JS}
dpath='/tmp/gam/probeC/done_p%d.txt'%PART;done=set(open(dpath).read().split()) if os.path.exists(dpath) else set();dlog=open(dpath,'a')
dt=[('r','<i4'),('c','<i4'),('v','<c8')];t0=time.time();p=0;idx=0
for cc in range(ncol):
  dj=[j for j in range(n) if col[j]==cc]
  for t in range(T):
    owners=[(j,loc[j][t]) for j in dj if t<len(loc[j])]
    if not owners: continue
    idx+=1
    if idx%NPART!=PART or ('%d_%d'%(cc,t)) in done: continue
    v=np.zeros(off,complex);own=np.full(n,-1)
    for j,oc in owners:
        v[oc]=1.0
        for jr in nb[j]: own[jr]=oc
    dc=np.zeros((2*K+1,nm,n),complex);dc[K]=(Wm@v).reshape(nm,n)
    out=GJ.jac_array(C,cb,Om,dc,real=False)
    for j in JS:
        Rk=out[K+j].reshape(nm*n);red=np.r_[Rk[ri],WoH@Rk];oc=own[rdof];mk=(oc>=0)&(np.abs(red)>0)
        a=np.empty(int(mk.sum()),dtype=dt);a['r']=np.nonzero(mk)[0];a['c']=oc[mk];a['v']=red[mk];a.tofile(fh[j]);fh[j].flush()
    dlog.write('%d_%d\n'%(cc,t));dlog.flush();p+=1
    if p%50==0: print('probe %d %.0fs'%(p,time.time()-t0),flush=True)
np.save('/tmp/gam/probeC/meta.npy',np.array([off,len(ii),len(oo)]));print('done',flush=True)
