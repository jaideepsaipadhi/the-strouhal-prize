"""907: DIRECT count (no iteration): inertia of Q - eta V on the finite element space, by block elimination in r (LDL^T of each front, negative pivots summed).
 Same arguments and environment as count2d.py (KH MX - eta E0 sg TAG).  env C0: count Q - eta V - C0 sum_{k!=0}|z_k|^2."""
import sys,ctypes,os
src=open('count2d.py').read();src=src[:src.index("# ---- V-orthonormal radial bases")];exec(compile(src,'c2d','exec'))
from scipy.linalg.lapack import dsytrf,dsytrs
asm=ctypes.CDLL('/tmp/w907/asm.so');PDi=lambda a:a.ctypes.data_as(ctypes.POINTER(ctypes.c_int));PDd=lambda a:a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
Ks,Ps,Ms=[np.array(v,np.int32) for v in zip(*[(k,p_,m) for k in range(KH+1) for m in range(1 if k%2==0 else 0,MX+1) for p_ in ((0,) if k==0 else (0,1))])];A=len(Ks)
if MEANK>=0: sel=Ks==(1 if MEANK%2 else 2 if MEANK else 0);Ks,Ps,Ms=Ks[sel],Ps[sel],Ms[sel];A=len(Ks)
terms=[(0,0),(1,1),(0,2),(1,3),(0,4),(2,4),(3,5),(3,6),(4,7)]                       # (type, field index)
pk=np.zeros((8,8),int);n=0
for i in range(8):
    for j in range(i,8): pk[i,j]=pk[j,i]=n;n+=1
Et=[np.asarray(C.basis.eval(rq,d)) for d in range(3)]                               # (nq, n)
rad=lambda q:np.array([Et[1][q],Et[0][q]/rq[q],Et[2][q],Et[1][q]/rq[q]-Et[0][q]/rq[q]**2,Et[1][q]/rq[q],Et[0][q]/rq[q]**2,Et[0][q],Et[1][q],Et[0][q]/rq[q]])
C0=float(os.environ.get('C0','0'));ne=len(nodes)-1;act=[]
for e in range(ne): s_=slice(e*QP,(e+1)*QP);act.append(np.nonzero(sum(abs(Et[d][s_]).max(0) for d in range(3))>1e-12)[0])
tr_=[j for r0 in (float(nodes[0]),float(nodes[-1])) for d in (0,1) for j in np.nonzero(abs(np.asarray(C.basis.eval(np.array([r0]),d))[0])>1e-12)[0]];act=[np.array([j for j in a if j not in tr_]) for a in act]
print('angular/time dimension %d, radial functions %d (removed %s), elements %d, front size <= %d'%(A,len(set(np.concatenate(act))),sorted(set(tr_)),ne,max(len(a) for a in act)*A),flush=True)
def inertia(ld,ip):
    n=len(ip);i=0;neg=0;mn=1e99
    while i<n:
        if ip[i]>0 or i==n-1: d=ld[i,i];neg+=d<0;mn=min(mn,abs(d));i+=1
        else: a,b,c_=ld[i,i],ld[i+1,i],ld[i+1,i+1];w=np.linalg.eigvalsh([[a,b],[b,c_]]);neg+=int((w<0).sum());mn=min(mn,abs(w).min());i+=2
    return int(neg),mn
def element(e):
    J=act[e];nj=len(J);F_=np.zeros((nj*nj,A*A));ty=np.array([t for t,_ in terms],np.int32)
    for q in range(e*QP,(e+1)*QP):
        q8=Qp[:,:,q,:].astype(float)                                              # (NT,NH,36)
        q8[:,:,pk[2,2]]-=eta*nu*W[q];q8[:,:,pk[3,3]]-=2*eta*nu*W[q];q8[:,:,pk[4,4]]-=eta*nu*W[q]            # - eta V
        h=np.fft.rfft(q8,axis=1)[:,:2*MX+1];cc_,cs_=h.real,-h.imag;f=lambda a:np.ascontiguousarray(np.moveaxis(np.fft.ifft(a,axis=0)[:2*KH+1]*NT,2,0));Cc_,Cs_=f(cc_),f(cs_)
        R=rad(q)[:,J]
        for c_,(tc,ic) in enumerate(terms):
            out=np.empty((9,A,A));asm.asmc(A,PDi(Ks),PDi(Ps),PDi(Ms),tc,9,PDi(ty),PDi(np.array([pk[ic,i] for _,i in terms],np.int32)),2*KH+1,2*MX+1,PDd(Cc_.view(float)),PDd(Cs_.view(float)),ctypes.c_double(Om),PDd(out))
            F_+=np.einsum('i,dj->ijd',R[c_],R).reshape(nj*nj,9)@out.reshape(9,A*A)
    if C0:
        s_=slice(e*QP,(e+1)*QP);w_=W[s_]*NT*NH*C0;ff=np.einsum('q,qi,qj->ij',w_/rq[s_]**2,Et[0][s_][:,J],Et[0][s_][:,J]);gg=np.einsum('q,qi,qj->ij',w_,Et[1][s_][:,J],Et[1][s_][:,J]);na=np.where(Ks>0,.5,0.)*np.where(Ms>0,.5,1.);da=np.arange(A)*(A+1);F_[:,da]-=ff.reshape(-1,1)*(na*Ms**2)+gg.reshape(-1,1)*na
    return J,F_.reshape(nj,nj,A,A).transpose(0,2,1,3).reshape(nj*A,nj*A)
if __name__=='__main__':
    t0=time.time();carry=None;tot=0
    for e in range(ne):
        J,Fm=element(e);t1=time.time();nx=set(act[e+1]) if e+1<ne else set();el=[i for i,j in enumerate(J) if j not in nx];kp=[i for i,j in enumerate(J) if j in nx];ix=lambda L_:np.concatenate([np.arange(i*A,(i+1)*A) for i in L_]) if L_ else np.zeros(0,int)
        if carry is not None:
            cj,S_=carry;p_=ix([int(np.nonzero(J==j)[0][0]) for j in cj]);Fm[np.ix_(p_,p_)]+=S_
        Fm=.5*(Fm+Fm.T);ie,ik=ix(el),ix(kp);Ke=np.asfortranarray(Fm[np.ix_(ie,ie)]);Kk=Fm[np.ix_(ie,ik)];Kkk=Fm[np.ix_(ik,ik)];del Fm
        d_=1/np.sqrt(abs(np.diag(Ke)));Ke*=d_[:,None];Ke*=d_;Kk=d_[:,None]*Kk;ld,ip,info=dsytrf(Ke,lower=1,overwrite_a=1,lwork=64*len(ie));assert info==0,info;ng,mn=inertia(ld,ip);tot+=ng
        if len(ik): X_,info=dsytrs(ld,ip,np.asfortranarray(Kk),lower=1);carry=([J[i] for i in kp],Kkk-Kk.T@X_)
        print('element %2d r in [%.2f,%.2f]: negative pivots %d (total %d), smallest scaled pivot %.1e  assembly %.0fs total %.0fs'%(e,nodes[e],nodes[e+1],ng,tot,mn,t1-t0,time.time()-t0),flush=True)
    print('INERTIA: %d negative directions of Q - %.2f V  - C0|z_k|^2, C0=%.4f  (KH %d MX %d NT %d NH %d, sg %d, MAT %d, E0 %.2f)'%(tot,eta,C0,KH,MX,NT,NH,sg,MAT,E0))
