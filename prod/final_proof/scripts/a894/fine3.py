"""usage: fine1.py p M Min K tol : y = DF_fine^{-1} F_fine(orbit): the real Newton correction to the discretisation error.  Two-level preconditioner (exact coarse mean-flow inverses + fine Stokes), GMRES in the fine H2 inner product."""
import os,sys,numpy as np
p,MF,MI,K=map(int,sys.argv[1:5]);tol=float(sys.argv[5]);os.environ['GAL_BC_G']='/tmp/g48_M%d.npz'%MF
from space import *
log=lambda *a:print(*a,flush=True);BM=240;NB=2*BM+1;d=MF-BM;S='10,%d,%d,%d,G8:2,Z8.0:%d'%(p,MF,K,MI);C=gc._core_for(S);n=C.n;nm=2*MF+1;Z=C.zone
q=np.load(OUT+'/orbit_r5b.npz');c0=padK(q['c'],K);Om=float(q['Om']);f0=np.load(OUT+'/fine_p%d_M%d_K16.npz'%(p,MF));I=f0['I'];R0=f0['R'][:K+1]
Sc=Space(K)
def up(cc): c=np.zeros((2*K+1,nm,n),complex);c[:,d:d+NB]=np.einsum('ij,kmj->kmi',I,cc,optimize=True);return c
cb=gf.P_S(gf.make_real(up(c0)),-1);cr=orbit(K)[0];gc.set_phase_ref(S,gf.P_S(gf.make_real(up(cr)),-1));xb=gc.pack_x(cb,Om,S)
ti=list(C.basis.trace_idx);ti0=list(Sc.C.basis.trace_idx);rq,wq=np.asarray(C.rq),np.asarray(C.wq)
GS=np.zeros((MF+1,n,n));GH=np.zeros((MF+1,n,n));E_=[np.asarray(C.basis.eval(rq,k)) for k in range(3)];W=(2*np.pi*wq*rq)[:,None];ir=(1/rq)[:,None];A=lambda a,b:(a*W).T@b
for a in range(0,len(rq),16):
    r=rq[a:a+16];w_=(2*np.pi*wq[a:a+16]*r)[:,None];Ar,At=C.test_fields(r)
    for m in range(MF+1): GS[m]+=((Ar[MF+m].conj()*w_).T@Ar[MF+m]+(At[MF+m].conj()*w_).T@At[MF+m]).real
del Ar,At
for m in range(MF+1):
    e0,e1,e2=E_;ur=m*e0*ir;ut=e1;dr=m*(e1*ir-e0*ir**2);a1=(m*m*e0*ir-e1)*ir;a2=m*(e1-e0*ir)*ir;GH[m]=A(ur,ur)+A(ut,ut)+A(dr,dr)+A(e2,e2)+A(a1,a1)+A(a2,a2)
act=np.asarray(Z.act);am=abs(np.arange(-MF,MF+1));SI={}
import gal_bc as bc
MTR=int(os.environ.get('MTR','48'))
_cl=bc.closure_for(MF,C.basis.nodes[-1],2./C.nu);_AB=[np.asarray(z) for z in _cl.dense_blocks(0,Om)];_E=np.stack([C.basis.eval(np.array([C.basis.nodes[-1]]),dd)[0] for dd in range(4)],0)
for m in range(-MF,MF+1):                                        # nu*Stokes bulk rows + m-diagonal of the closure in the trace rows
    J=np.array([j for j in np.nonzero(act[MF+m])[0] if j not in ti[:2] or abs(m)>MTR]);B=.04*.5*(GS[abs(m)]+GS[abs(m)].T).astype(complex)
    for t_,Bl in zip(ti[:2],_AB):
        if t_==ti[1] or m!=0: B[t_]=Bl[:,MF+m,MF+m]@_E
    B=B[np.ix_(J,J)];r_=1/abs(B).max(1);B=r_[:,None]*B;c_=1/abs(B).max(0);SI[m]=(J,(c_[:,None]*np.linalg.pinv(B*c_,rcond=1e-13)*r_).astype(np.complex64))
G=GS+GH
def cU(x): return np.asarray(gc.unpack_x(x,S)[0])
def pk(c,o=0.): return gc.pack_x(gf.P_S(gf.make_real(c),-1),o,S)
def met(x,G):
    c=cU(x);Y=np.einsum('mij,kmj->kmi',G[am],c,optimize=True);return np.concatenate([GJ.pack_adjoint(Y)[Z._rowmask],x[-1:]])
def full(R): o=np.zeros((2*K+1,nm,n),complex);o[K:]=R;o[:K]=np.conj(R[:0:-1,::-1]);return o
def coarse(R,ph=0.,tolc=1e-5):
    """full reduced-space Newton solve: y_c = A_coarse (restricted rows)"""
    Rc=np.einsum('ij,kmi->kmj',I,R[:,d:d+NB],optimize=True);nz=np.arange(NB)!=BM
    Rc[:,nz,ti0[0]]=R[:,d:d+NB][:,nz,ti[0]];Rc[:,:,ti0[1]]=R[:,d:d+NB,ti[1]]
    r=np.concatenate([Sc.mulH(Sc.V,cl(k),Rc[k]) for k in range(K+1)]);r[Sc.sl(0)]=r[Sc.sl(0)].real
    return r
def finev(R):
    E=np.zeros_like(R)
    for m,(J,F) in SI.items(): E[:,MF+m][:,J]=R[:,MF+m][:,J]@F.T
    return full(E)
def J(x): y=GJ.jac_action(xb,x,S);return cU(y)[K:],y[-1]
def report(x,tag):
    a=[np.sqrt(abs(x@met(x,g))) for g in (GS,GH)];c=cU(x);Y=np.einsum('mij,kmj->kmi',G[am],c,optimize=True);h=np.einsum('kmi,kmi->km',c.conj(),Y).real;kk=[np.sqrt(h[K+k].sum()*(2 if k else 1)) for k in range(K+1)]
    tw=np.array([1.]+[2**.5]*K);log('   l1 total %.3e'%(np.array(kk)*tw).sum());log('%s |y|: Stokes %.3e  H1 %.3e  H2 %.3e  dOm %.2e | by k: %s | |m|<=96 %.1e 97-176 %.1e >176 %.1e'%(tag,a[0],a[1],np.hypot(*a),x[-1],' '.join('%.1e'%v for v in kk[:8]),*[np.sqrt(h[:,(am>=u)&(am<=v)].sum()) for u,v in ((0,96),(97,176),(177,999))]))
dS=np.sqrt(np.maximum(np.array([np.diag(GS[abs(m)]) for m in range(-MF,MF+1)]),1e-300))
def show(R,tag):
    q=abs(R)**2/dS**2*act;q[:,:,ti[:2]]=0;log('  ',tag,'bulk residual (diag-scaled) %.2e trace %.2e | m<=48,96,128,176,208:'%(np.sqrt(q.sum()),np.linalg.norm(R[:,:,ti[:2]])),' '.join('%.1e'%np.sqrt(q[:,(am>a)&(am<=b_)].sum()) for a,b_ in ((-1,48),(48,96),(96,128),(128,176),(176,999))))
el=C.basis.elems;_V=abs(np.asarray(C.basis.eval(np.array([.5*(e[0]+e[1])*1.0007 for e in el]),0)))>1e-13;_V=_V|(abs(np.asarray(C.basis.eval(np.array([e[0]+.2137*(e[1]-e[0]) for e in el]),0)))>1e-13)
eb=np.array([max([el[e][1] for e in range(len(el)) if _V[e,j]] or [-1]) for j in range(n)]);tr=np.isin(np.arange(n),ti[:2]);out={}
parts=dict(wall=(eb<4)&~tr,mid=(eb>=4)&(eb<43)&~tr,last=(eb>=43)&~tr,trace=tr)
for pn,sel in parts.items():
    R=R0*sel;log('==',pn,int(sel.sum()),'dofs');show(R,'start');yf=pk(finev(R));report(yf,'fine part');y1,p1=J(yf);r=R-y1;show(r,'after fine');c=cU(yf);Y=np.einsum('mij,kmj->kmi',G[am],c,optimize=True)
    out['r_'+pn]=coarse(r);out['ph_'+pn]=-p1;out['kf_'+pn]=np.sqrt(np.einsum('kmi,kmi->k',c.conj(),Y).real[K:])
np.savez(OUT+'/two_stage.npz',K=K,**out);log('ALLDONE')
