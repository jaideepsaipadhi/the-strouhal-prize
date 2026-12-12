"""858: exact-mean outer blocks of the reduced PC by coloured probing of J0 (k-diagonal, all m, all k at once)."""
import os,sys; os.environ.update(GAL_R='48',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,time,scipy.sparse as sp,gal_jac as GJ
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None)
C=R.C;K,M,n=R.K,R.M,R.n;nm=2*M+1
c,Om=gc.unpack_x(x,S);c0=np.zeros_like(c);c0[K]=c[K]
# sparse Wm and splits exactly as build_pc
rows,cols,vals=[],[],[];off=0;colof=[]
for j,Wj in enumerate(R.W):
    mi,ci=np.nonzero(np.abs(Wj)>0);rows.append(mi*n+j);cols.append(off+ci);vals.append(Wj[mi,ci]);colof.append(np.arange(off,off+Wj.shape[1]));off+=Wj.shape[1]
Wm=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(nm*n,off))
ci_=np.concatenate([np.full(Wj.shape[1],bool(b_)) for Wj,b_ in zip(R.W,R.isband)]);ii,oo=np.nonzero(ci_)[0],np.nonzero(~ci_)[0]
ri=np.asarray(abs(Wm[:,ii].tocsc()).argmax(0)).ravel();Wo=Wm[:,oo].tocsc();WoH=Wo.conj().T.tocsr()
odof=np.concatenate([np.full(Wj.shape[1],j) for j,(Wj,b_) in enumerate(zip(R.W,R.isband)) if not b_])
rdof=ri%n                                    # radial dof of each inner selected row
# element-sharing graph
b=C.basis;sup=[set() for _ in range(n)]
for e,(a,bb) in enumerate(b.elems):
    rr=np.linspace(a,bb,7)[1:-1];V=np.abs(np.asarray(b.eval(rr,0))).max(0)+np.abs(np.asarray(b.eval(rr,1))).max(0)
    for j in np.nonzero(V>1e-14)[0]: sup[j].add(e)
nb=[{j2 for j2 in range(n) if sup[j]&sup[j2]} for j in range(n)]
outer_d=sorted(set(odof));col={}
for j in outer_d:                            # distance-2 greedy colouring
    bad={col[j2] for jr in nb[j] for j2 in nb[jr] if j2 in col}
    col[j]=min(set(range(len(outer_d)+1))-bad)
ncol=max(col.values())+1;nper={j:int((odof==j).sum()) for j in outer_d};T=max(nper.values())
print('outer dofs',len(outer_d),'colours',ncol,'max cols/dof',T,'probes',ncol*T,flush=True)
loc={j:np.nonzero(odof==j)[0] for j in outer_d}
PART,NPART=int(os.environ.get('PART',0)),int(os.environ.get('NPART',1))
fh={(nm_,k):open('/tmp/gam/probe/%s_%02d_p%d.bin'%(nm_,k,PART),'ab') for nm_ in ('A22','A12') for k in range(K+1)}
done_set=set(open('/tmp/gam/probe/done_p%d.txt'%PART).read().split()) if os.path.exists('/tmp/gam/probe/done_p%d.txt'%PART) else set()
dlog=open('/tmp/gam/probe/done_p%d.txt'%PART,'a')
def W_(key,r,c_,v):
    f=fh[key];np.asarray(r,np.int32).tofile(f) if False else None
    a=np.empty(len(r),dtype=[('r','<i4'),('c','<i4'),('v','<c8')]);a['r']=r;a['c']=c_;a['v']=v;a.tofile(f)
np.save('/tmp/gam/probe/rowdof_A22.npy',odof);np.save('/tmp/gam/probe/rowdof_A12.npy',rdof);np.save('/tmp/gam/probe/TI.npy',np.asarray(C.basis.trace_idx))
orow_dof=odof;TI=np.asarray(C.basis.trace_idx);t0=time.time();p=0
for cc in range(PART,ncol,NPART):
  dj=[j for j in outer_d if col[j]==cc]
  for t in range(T):
    owners=[(j,loc[j][t]) for j in dj if t<nper[j]]
    if not owners or ('%d_%d'%(cc,t)) in done_set: continue
    v=np.zeros(Wo.shape[1],complex);own=np.full(n,-1)
    for j,oc in owners:
        v[oc]=1.0
        for jr in nb[j]: own[jr]=oc
    u=(Wo@v).reshape(nm,n);dc=np.zeros((2*K+1,nm,n),complex)
    for k in range(K+1): dc[K+k]=u
    out=GJ.jac_array(C,c0,Om,dc,real=False)
    for k in range(K+1):
        Rk=out[K+k].reshape(nm*n);ro=WoH@Rk;ocol=own[orow_dof];msk=(ocol>=0)&(np.abs(ro)>0)
        if k>=4: msk&=np.isin(orow_dof,TI)
        W_(('A22',k),np.nonzero(msk)[0],ocol[msk],ro[msk])
        rin=Rk[ri];icol=own[rdof];mk=(icol>=0)&(np.abs(rin)>0)
        if k>=4: mk&=np.isin(rdof,TI)
        W_(('A12',k),np.nonzero(mk)[0],icol[mk],rin[mk])
    for f in fh.values(): f.flush()
    dlog.write('%d_%d\n'%(cc,t));dlog.flush();p+=1
    if p%50==0: print('probe %d  %.0fs'%(p,time.time()-t0),flush=True)
np.save('/tmp/gam/probe/dims.npy',np.array([len(oo),len(ii)]));print('done',time.time()-t0,flush=True)
