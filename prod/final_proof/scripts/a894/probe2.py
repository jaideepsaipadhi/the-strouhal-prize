"""usage: probe2.py s part nparts [test]: localised probing. Column of dof j uses only the quadrature radii where phi_j lives (exact: the operator is linear and local in r). Trial=test=V, closure rows off."""
import sys;from common import *
s,PART,NP=map(int,sys.argv[1:4]);TEST=len(sys.argv)>4
R=Reduced(SPEC%1,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda *a:None);cp,Om=orbit(1);cm=np.zeros_like(cp);cm[1]=cp[1];C=R.C;V=bases(R)[s];o=offs(V);n=C.n;M=C.M;nm=2*M+1;N=int(o[-1]);t0i=C.basis.trace_idx[0]
rq,wq=np.asarray(C.rq).copy(),np.asarray(C.wq).copy();act=sum(abs(np.asarray(C.basis.eval(rq,k))) for k in range(4))>0
grp={}
for j in range(n): grp.setdefault(id(V[j]),[]).append(j)
grp=[np.array(J) for J in grp.values()];dof=np.concatenate([np.full(V[j].shape[1],j) for j in range(n)]);print('N',N,'n',n,'radii',len(rq),'mean support',act.sum(0).mean(),flush=True)
def app(j,col,h,full=False):
    dc=np.zeros_like(cm);dc[h][:,j]=col
    if not full: ix=np.nonzero(act[:,j])[0];C.rq,C.wq=rq[ix],wq[ix]
    try: return GJ.jac_array(C,cm,Om,dc,real=False,bc_rows=False)[h]
    finally: C.rq,C.wq=rq,wq
if TEST:
    rng=np.random.default_rng(0)
    for j in (3,40,n//2,int(t0i),n-5,n-1):
        v=V[j][:,3];t=time.time();a=app(j,v,1);t1=time.time();b=app(j,v,1,True);print('dof',j,'local vs full %.1e'%(np.linalg.norm(a-b)/np.linalg.norm(b)),'%.3fs vs %.3fs'%(t1-t,time.time()-t1),flush=True)
    sys.exit()
fD=OUT+'/D.npy'
if s==0 and PART==0 and not os.path.exists(fD):
    D=np.zeros((nm,n,n),complex);one=np.ones(nm)
    for j in range(n): D[:,:,j]=app(j,one,2)-app(j,one,1)
    np.save(fD+'.t.npy',D);os.replace(fD+'.t.npy',fD);print('D done',flush=True)
cols=np.arange(N)[PART::NP];CH=600;t0=time.time()
for ch in range(0,len(cols),CH):
    f='%s/A_s%d_p%d_%05d.npz'%(OUT,s,PART,ch)
    if os.path.exists(f): continue
    r_,c_,v_,g0=[],[],[],[];cc=cols[ch:ch+CH]
    for q in cc:
        j=dof[q];y=app(j,V[j][:,q-o[j]],1);g0.append(y[M,t0i]);z=np.zeros(N,complex)
        for J in grp: z[(o[J][None]+np.arange(V[J[0]].shape[1])[:,None])]=V[J[0]].conj().T@y[:,J]
        nz=np.nonzero(z)[0];r_.append(nz.astype(np.int32));c_.append(np.full(len(nz),q,np.int32));v_.append(z[nz])
    np.savez(f+'.t.npz',r=np.concatenate(r_),c=np.concatenate(c_),v=np.concatenate(v_),cc=cc,g0=np.array(g0));os.replace(f+'.t.npz',f);print(ch,'%.0fs'%(time.time()-t0),flush=True)
print('ALLDONE',flush=True)
