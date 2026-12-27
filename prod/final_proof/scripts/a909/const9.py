"""909: constants of the abstract part.  Largest value of   int w(r,th) |P J z|^2  /  |z|_+^2   over the spline space of modes9.py, |z|_+^2 = the reserve in condition (A):
 eta nu|grad z|^2 + C0 |z~|^2 + DEL eps|curl D_t T psi|^2 + DEL eps0 |curl D_t P0 psi|^2.   P = oscillating part or steady part.   Lanczos for R^{-1}B.
 usage: const9.py K nxi hs RM - 1     env g6, parameters of form.py (RESL=1), WX = npz with the weight max_{|c|=1} sup_t |X c|^2 (rk, nxi, M at the nodes of this grid), NIT"""
import sys,os;HERE=os.path.dirname(os.path.abspath(__file__));src=open(HERE+'/modes9.py').read();exec(src.split("VM=vmatrix()")[0]);import form
NIT=int(os.environ.get('NIT','30'));RHO0=float(os.environ.get('RHO0','800'))
def reserve(rr,th,Bf):
    s=form.ETA,form.C0,form.DEL;C1=cform(m,rr,th,Bf)[:,:,:H][:,:,:,:,:H];form.ETA=form.C0=form.DEL=0.;C0_=cform(m,rr,th,Bf)[:,:,:H][:,:,:,:,:H];form.ETA,form.C0,form.DEL=s;return C0_-C1
def band(pt):
    """element matrices of a pointwise matrix function pt(e) -> (NQ ns, 6,H,6,H), as in modes9.element"""
    def el(e):
        s=slice(e*NQ,(e+1)*NQ);ns=G.th.shape[1];C=pt(e);t=1/tx_[s];tr,txx,trx,trr=tr_[s],txx_[s],trx_[s],trr_[s];z=0*t;o=z+1
        A=np.array([[z,z,(-tr**2*t**3*txx+(2*tr*t*trx-trr)*t),o,-2*tr*t,tr**2*t**2],[z,z,(-t**2*trx+tr*t**3*txx),z,t,-tr*t**2],[z,z,-t**3*txx,z,z,t*t],[z,o,-tr*t,z,z,z],[z,z,t,z,z,z],[o,z,z,z,z,z]])
        w=G.dA[s]/G.r[s]**2*2;q=(PD+1)**2;bt=G.B[:,e];dd=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2));C=C.reshape(NQ,nxi,NQ,6,H,6,H);A=A.reshape(6,6,NQ,nxi,NQ);out=np.zeros((nxi,q*H,q*H))
        for n in range(nxi):
            D=np.stack([np.einsum('qi,sj->qsij',bt[a],G.C[c,n],optimize=True) for a,c in dd],0).reshape(6,NQ*NQ,q);Bs=np.einsum('fgp,gpv->pfv',A[:,:,:,n].reshape(6,6,-1),D,optimize=True);c=C[:,n].reshape(NQ*NQ,6,H,6,H)*w.reshape(NQ,nxi,NQ)[:,n].reshape(-1)[:,None,None,None,None];Y=np.einsum('pfagb,pgv->pfabv',c,Bs,optimize=True);out[n]=(Bs.reshape(-1,q).T@Y.reshape(NQ*NQ*6,-1)).reshape(q,H,H,q).transpose(0,1,3,2).reshape(q*H,q*H)
        return out
    return el
W_=(PD+1)*nb;I0=[np.outer(ix>=0,ix>=0).ravel() for ix in CI];II=np.concatenate([(ix[:,None]*W_+ix[None]).ravel()[g] for ix,g in zip(CI,I0)])
def assemble_(el):
    """upper block band (NL, PD+1, nb, nb)"""
    o=np.zeros((NL+PD+1,PD+1,nb,nb),np.float32)
    for e in range(ne):
        E=el(e);S=np.bincount(II,np.concatenate([E[n].ravel()[I0[n]] for n in range(nxi)]),W_*W_).reshape(PD+1,nb,PD+1,nb)
        for a in range(PD+1):
            for b in range(a,PD+1): o[e+a,b-a]+=S[a,:,b]
    return o[:NL]
def apply_(o,x):
    y=np.einsum('lab,lb->la',o[:,0],x);
    for d in range(1,PD+1): y[:-d]+=np.einsum('lab,lb->la',o[:-d,d],x[d:]);y[d:]+=np.einsum('lab,la->lb',o[:-d,d],x[:-d])
    return y
def top(o,name,fac,cf):
    rng=np.random.default_rng(0);w=apply_(o,rng.normal(size=(NL,nb)));w[:2]=0;x=solve(fac,cf,w);rq=w;n_=np.sqrt((x*rq).sum());q=x/n_;rq=rq/n_;Q=[];RQ=[];al,be=[],[]
    for it in range(NIT):
        w=apply_(o,q);al.append((q*w).sum());Q.append(q.astype(np.float32));RQ.append(rq.astype(np.float32));x=solve(fac,cf,w);r=w.copy();r[:2]=0
        if nc: pass
        for _ in range(2):
            c=[float((a*x).sum()) for a in RQ]
            for ci,a,b in zip(c,Q,RQ): x-=ci*a;r-=ci*b
        n_=np.sqrt(max((x*r).sum(),1e-300));be.append(n_);q=x/n_;rq=r/n_
    th,Z=sl.eigh_tridiagonal(al,be[:-1]);v=sum(Z[j,-1]*Q[j].astype(float) for j in range(NIT));e=(v*apply_(o,v)).sum(1);gr=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(NL)]));log('%s: largest ratio %.4g , square root %.4g  (next %s ; residual %.1e ; centre r=%.0f)'%(name,th[-1],np.sqrt(th[-1]),' '.join('%.3g'%v for v in th[-4:-1][::-1]),be[-1]*abs(Z[-1,-1])/th[-1],(e*gr).sum()/e.sum()));return th[-1]
if __name__=='__main__':
    t0=time.time()
    def Rpt(e): s=slice(e*NQ,(e+1)*NQ);r=G.r[s,0];th=G.th[s];return reserve(np.repeat(r,th.shape[1]),th.ravel(),base(r,th).reshape(7,KB+1,-1))
    element=band(Rpt);fac,cf,neg,_=factor();log('K %d, r<%g: |z|_+^2 factorised, negative pivots %d (must be 0)  (%.0fs)'%(K,RM,neg,time.time()-t0))
    WX=np.load(os.environ['WX']) if os.environ.get('WX') else None;cN2=1/(ETA*nu)
    if WX is not None: assert np.allclose(WX['rk'],rk) and int(WX['nxi'])==nxi
    def Bpt(kind):
        def f(e):
            s=slice(e*NQ,(e+1)*NQ);r=G.r[s,0];th=G.th[s];rr=np.repeat(r,th.shape[1]);tt=th.ravel();Bf=base(r,th).reshape(7,KB+1,-1);_,(cr,ct)=cform(m,rr,tt,Bf,maps='J');cr,ct=cr[:,:,:,:H],ct[:,:,:,:H];P=(m.k>0)*1. if kind[0]=='o' else (m.k==0)*1. if kind[0]=='s' else 1.+0*m.k;e0=form.eps2(rr,tt)[0];mm=np.minimum(cN2,1/np.maximum(DEL*e0,1e-9))/cN2                    # weight of steady forces T_11 relative to 1/(eta nu)
            if kind=='en':                                                             # - J z . S J z  with the full time-dependent strain S(t), all harmonics
                q=np.einsum('ikn,kt->int',Bf,m.ph,optimize=True).real;Sr,St=m.M(q[3]),m.M(.5*(q[4]-q[2]));f_=lambda a,S,b:np.einsum('nkfa,nkl,nlgb->nfagb',a,S,b,optimize=True);o=f_(cr,Sr,cr)-f_(ct,Sr,ct);x=f_(ct,St,cr);return o+x+x.transpose(0,3,4,1,2)
            w={'1':1+0*rr,'x':WX['M'][s].ravel() if WX is not None else None,'y':(WX['M'][s].ravel()*mm) if WX is not None else None,'r':(rr<RHO0)*1.,'s':None}[kind[1]]
            if kind[1]=='s': q=np.einsum('ikn,kt->int',Bf,m.ph,optimize=True).real;w=np.sqrt(q[3]**2+.25*(q[4]-q[2])**2).max(1)
            return np.einsum('n,k,nkfa,nkgb->nfagb',w,P,cr,cr,optimize=True)+np.einsum('n,k,nkfa,nkgb->nfagb',w,P,ct,ct,optimize=True)
        return f
    NM={'en':'- J z . S J z, all harmonics','ax':'|X|^2 |J z|^2, all harmonics','ar':'|J z|^2 on r<%g, all harmonics'%RHO0,'as':'|S| |J z|^2, all harmonics','o1':'|J z|^2, oscillating part','or':'|J z|^2 on r<%g, oscillating'%RHO0,'ox':'|X|^2 |J z|^2, oscillating part','sy':'|X|^2 m^2 |J z|^2, steady part','sx':'|X|^2|J z|^2, steady part','sr':'|J z|^2 on r<%g, steady part'%RHO0,'os':'|S| |J z|^2, oscillating part','ss':'|S||J z|^2, steady part'}
    for kd in os.environ.get('KINDS','o1,sr,ss,os').split(','): o=assemble_(band(Bpt(kd)));top(o,NM[kd],fac,cf);del o
    log('done %.0fs'%(time.time()-t0))
