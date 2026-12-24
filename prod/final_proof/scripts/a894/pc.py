"""894: exact per-harmonic inverse P_k = J0_k^{-1} for any k, block-tridiagonal in r (c64 factors + c128 refinement on the exact block)."""
from common import *
import scipy.linalg as sla,glob,gal_bc as bc
import pickle
def dumpmm(f,obj):
    """pickle with all array buffers out of band in one 64-byte aligned file, so that loading memory-maps them (evictable pages)"""
    B=[];h=pickle.dumps(obj,protocol=5,buffer_callback=B.append);B=[b.raw() for b in B];of=[];p=0
    with open(f+'.t','wb') as g:
        for b in B: g.write(b);q=len(b);of.append((p,q));z=(-q)%64;g.write(b'\0'*z);p+=q+z
    pickle.dump((h,of),open(f+'.h','wb'));os.replace(f+'.t',f)
def loadmm(f):
    h,of=pickle.load(open(f+'.h','rb'));m=memoryview(np.memmap(f,np.uint8,'r'));z=pickle.loads(h,buffers=[m[p:p+q] for p,q in of]);d=z['d']
    d['S']=[(a,np.array(p)) for a,p in d['S']];d['Sp']=(d['Sp'][0],np.array(d['Sp'][1]))      # getrs shifts the pivots in place: must be writable
    return z
class PC:
    dt=np.complex64
    def __init__(self,R,Om,ks=None,refine=2,adj=False,keep=True,log=lambda *a:print(*a,flush=True)):
        self.R,self.Om,self.nit,self.log=R,Om,refine,log;C=self.C=R.C;self.K,self.M,self.n=R.K,R.M,R.n;self.nm=2*self.M+1
        self.V=bases(R);self.T=self.V;self.o={s:offs(v) for s,v in self.V.items()}
        self.grp={s:self._grp(v) for s,v in self.V.items()};self.A0,self.D={},{}
        Dm=np.load(OUT+'/D.npy',mmap_mode='r');n=self.n;b=C.basis;self.ti=np.asarray(b.trace_idx);self.sup=self._sup()
        self.E=np.stack([b.eval(np.array([b.nodes[-1]]),d)[0] for d in range(4)],0)
        for s in (0,1):
            if not any((k%2)==s for k in (ks if ks is not None else range(self.K+1))): continue
            N=self.o[s][-1];r_,c_,v_=[],[],[];g0=np.zeros(N,complex)
            for f in sorted(glob.glob('%s/A_s%d_p*.npz'%(OUT,s))):
                if f.endswith('.t.npz'): continue
                z=np.load(f);r_.append(z['r']);c_.append(z['c']);v_.append(z['v'])
                if 'g0' in z.files: g0[z['cc']]=z['g0']
            self.__dict__.setdefault('g0',{})[s]=g0;c=np.concatenate(c_);assert len(np.unique(c))==N,('columns probed',len(np.unique(c)),N)
            A=sp.csr_matrix((np.concatenate(v_),(np.concatenate(r_),c)),shape=(N,N));del r_,c_,v_,c
            m=abs(A).max();A.data[abs(A.data)<1e-17*m]=0;A.eliminate_zeros()
            V,T,o=self.V[s],self.T[s],self.o[s];r_,c_,v_=[],[],[]
            if s==1 and not os.path.exists(OUT+'/VTEST'):                                              # probed with the m=0 test entry doubled: remove the extra copy (exact m=0 rows from probe0.py)
                Y=np.full((N,n),np.nan,complex)
                for f in sorted(glob.glob(OUT+'/m0_p*.npz')):
                    if not f.endswith('.t.npz'): z=np.load(f);Y[z['cols']]=z['Y']
                assert np.isfinite(Y).all(),'m=0 rows missing';X=[]
                for i in range(n): v=V[i][M_:=self.M].conj();p=np.nonzero(abs(v)>0)[0];q=np.nonzero(abs(Y[:,i])>0)[0];X.append((np.repeat(o[i]+p,len(q)),np.tile(q,len(p)),np.outer(v[p],Y[q,i]).ravel()))
                A=(A-sp.csr_matrix((np.concatenate([x[2] for x in X]),(np.concatenate([x[0] for x in X]),np.concatenate([x[1] for x in X]))),shape=(N,N))).tocsr()
            self.A0[s]=A
            for j in range(n):                                    # col dof j, row dof i:  T_i^H diag_m(D[m,i,j]) V_j
                for i in np.nonzero(np.abs(Dm[:,:,j]).max(0)>0)[0]:
                    B=(T[i].conj().T*np.asarray(Dm[:,i,j]))@V[j];p,q=np.nonzero(abs(B)>0);r_.append(o[i]+p);c_.append(o[j]+q);v_.append(B[p,q])
            self.D[s]=sp.csr_matrix((np.concatenate(v_),(np.concatenate(r_),np.concatenate(c_))),shape=(N,N))
            log('class %d: N %d nnz A0 %.1fM D %.1fM'%(s,N,A.nnz/1e6,self.D[s].nnz/1e6))
            del r_,c_,v_,B,p,q,A;import gc,ctypes;gc.collect();ctypes.CDLL('libc.so.6').malloc_trim(0)          # 903: the assembly lists (~1 GB) stayed alive during factor()
        self.Q=None;self.cl={};
        self.PD=np.nonzero(np.any(C.pa!=0,0)|np.any(C.pb!=0,0))[0];self.F={}
        for k in (ks if ks is not None else range(self.K+1)):
            f='%s/F_%02d.mm'%(OUT,k)
            if os.path.exists(f):
                z=loadmm(f)
                if abs(z['Om']-Om)<1e-13:
                    self.F[k]=z['d'];self.cl[k]=z['cl']
                    if k==0: self.V2,q=conjV(self.V[0]);self.o2=offs(self.V2);self.Q=sp.block_diag(q,format='csr')
                    continue
            self.factor(k);dumpmm(f,dict(Om=Om,d=self.F[k],cl=self.cl[k]));z=loadmm(f);self.F[k]=z['d'];self.cl[k]=z['cl']
            if not keep: del self.F[k]
        if os.environ.get('PCLEAN'): self.A0,self.D={},{};import gc,ctypes;gc.collect();ctypes.CDLL('libc.so.6').malloc_trim(0)      # 903: factors only, no refinement (still a fixed invertible left preconditioner)
    def _grp(self,V):
        g={}
        for j,v in enumerate(V): g.setdefault(id(v),[]).append(j)
        return [np.array(J) for J in g.values()]
    def _sup(self):
        b=self.C.basis;sup=[set() for _ in range(self.n)]
        for e,(a,bb) in enumerate(b.elems):
            rr=np.linspace(a,bb,7)[1:-1];Q=np.abs(np.asarray(b.eval(rr,0))).max(0)+np.abs(np.asarray(b.eval(rr,1))).max(0)
            for j in np.nonzero(Q>1e-14)[0]: sup[j].add(e)
        return sup
    def _closure(self,k):
        """rows of ti0 (m!=0) and ti1 tested with T: closure of harmonic k (+ drag border at k=0)"""
        s=k%2;V,T,o=self.V[s],self.T[s],self.o[s];N=o[-1];ti=self.ti;M=self.M
        cl=bc.closure_for(M,self.C.basis.nodes[-1],2./self.C.nu);AB=[np.asarray(z) for z in cl.dense_blocks(k,self.Om)]
        jj=np.nonzero(np.abs(self.E).max(0)>0)[0];out=[]
        for t,Bl in zip(ti[:2],AB):
            TT=T[t].conj().T.copy()
            if t==ti[0]: TT[:,M]=0
            rows=np.zeros((TT.shape[0],N),complex)
            for j in jj: rows[:,o[j]:o[j+1]]+=TT@np.einsum('dab,d->ab',Bl,self.E[:,j])@V[j]
            if t==ti[0] and k==0 and self.k0border:
                U,Vk=bc.bordered_k0(self.C);Ut=np.asarray(U)[:,t];Vk=np.asarray(Vk)
                for j in range(self.n):
                    if Vk.ndim==1:
                        if j==ti[0]: rows[:,o[j]:o[j+1]]+=np.outer(TT@Ut,Vk@V[j])
                    elif np.any(Vk[:,j]): rows[:,o[j]:o[j+1]]+=np.outer(TT@Ut,Vk[:,j]@V[j])
            out.append(rows)
        return out
    k0border=True
    def _m0(self,s):
        """Galerkin row (m=0, ti0): (a,d) with row = a+k d.  Recovered from the probed A0 (harmonic 0) minus the k=0 closure; the fit residual checks the closure."""
        if s not in self.__dict__.setdefault('_m0c',{}):
            if os.path.exists(OUT+'/VTEST'):                      # probe2.py: V-tested, closure off, raw (m=0,ti0) Galerkin row stored
                Dm=np.load(OUT+'/D.npy',mmap_mode='r');V=self.V[s];t=self.ti[0];self._m0c[s]=(V[t].conj().T[:,self.M],self.g0[s],np.concatenate([Dm[self.M,t,j]*V[j][self.M] for j in range(self.n)]));return self._m0c[s]
            t=self.ti[0];o,V,T=self.o[s],self.V[s],self.T[s];Rt=self.A0[s][o[t]:o[t+1]].toarray();M=self.M
            c0=self._closure0(s);t0=T[t].conj().T[:,M];E=Rt-c0;nn=(t0.conj()@t0).real
            a=(t0.conj()@E)/nn if nn>1e-20 else np.zeros(E.shape[1],complex);fit=np.linalg.norm(E-np.outer(t0,a))/np.linalg.norm(Rt)
            Dm=np.load(OUT+'/D.npy',mmap_mode='r');d=np.concatenate([Dm[M,t,j]*V[j][M] for j in range(self.n)])
            self.log('class %d: k=0 closure row vs probed row, misfit %.1e'%(s,fit));self._m0c[s]=(t0,a,d)
        return self._m0c[s]
    def _closure0(self,s):
        """closure rows at harmonic 0 on parity class s (harmonic 0 was probed for both classes)"""
        V,T,o=self.V[s],self.T[s],self.o[s];M=self.M;t=self.ti[0];cl=bc.closure_for(M,self.C.basis.nodes[-1],2./self.C.nu);Bl=np.asarray(cl.dense_blocks(0,self.Om)[0])
        TT=T[t].conj().T.copy();TT[:,M]=0;rows=np.zeros((TT.shape[0],o[-1]),complex)
        for j in np.nonzero(np.abs(self.E).max(0)>0)[0]: rows[:,o[j]:o[j+1]]+=TT@np.einsum('dab,d->ab',Bl,self.E[:,j])@V[j]
        U,Vk=bc.bordered_k0(self.C);U,Vk=np.asarray(U),np.asarray(Vk);self.log('border shapes',U.shape,Vk.shape) if s else None
        for j in range(self.n):
            if Vk.ndim==2 and np.any(Vk[:,j]): rows[:,o[j]:o[j+1]]+=np.outer(TT@U[:,t],Vk[:,j]@V[j])
        return rows
    def block(self,k):
        """exact reduced J0_k (csr)"""
        s=k%2;o=self.o[s];N=o[-1];ti=self.ti;A=(self.A0[s]+k*self.D[s]).tocsr();rA,rB=self._closure(k)
        t0,a,d=self._m0(s);rA=rA+np.outer(t0,a+k*d);keep=np.ones(N);ix=np.concatenate([np.arange(o[t],o[t+1]) for t in ti[:2]]);keep[ix]=0
        P=sp.csr_matrix((np.ones(len(ix)),(ix,np.arange(len(ix)))),shape=(N,len(ix)));rows=sp.csr_matrix(np.concatenate([rA,rB]))
        self.cl[k]=(ix,rows);B=(sp.diags(keep)@A+P@rows).tocsr()
        if k==0:
            if self.Q is None: self.V2,q=conjV(self.V[0]);self.o2=offs(self.V2);self.Q=sp.block_diag(q,format='csr')
            B=(self.Q.conj().T@B@self.Q).tocsr()
        return B
    cls=lambda self,k: (self.o2 if k==0 else self.o[k%2])
    def Av(self,k,x):
        """exact block times vector, shared storage"""
        s=k%2;ix,rows=self.cl[k];x=self.Q@x if k==0 else x;y=self.A0[s]@x+k*(self.D[s]@x);y[ix]=rows@x
        return self.Q.conj().T@y if k==0 else y
    def AHv(self,k,y):
        s=k%2;ix,rows=self.cl[k];y=(self.Q@y if k==0 else y).copy();yi=y[ix].copy();y[ix]=0
        x=((self.A0[s].T@y.conj())+k*(self.D[s].T@y.conj())).conj()+rows.conj().T@yi
        return self.Q.conj().T@x if k==0 else x
    def factor(self,k):
        self.dt=np.complex128 if k<2 else np.complex64
        t0=time.time();A=self.block(k);o=self.cls(k);n=self.n;PD=set(self.PD);ne=max(max(x) for x in self.sup if x)+1
        G=[[] for _ in range(ne)]
        for j in range(n):
            if j not in PD: G[min(self.sup[j])].append(j)
        ix=lambda J:np.concatenate([np.arange(o[j],o[j+1]) for j in J]) if len(J) else np.zeros(0,int)
        G=[ix(g) for g in G if g];ip=ix(sorted(PD));A=A.tocsr();c64=self.dt
        rs=np.ones(A.shape[0]);cs=np.ones(A.shape[0]);As=A
        for _ in range(6):                                        # two-sided equilibration (Ruiz)
            r_=1/np.sqrt(np.maximum(np.asarray(abs(As).max(1).todense()).ravel(),1e-300));As=(sp.diags(r_)@As).tocsr();rs*=r_
            c_=1/np.sqrt(np.maximum(np.asarray(abs(As).max(0).todense()).ravel(),1e-300));As=(As@sp.diags(c_)).tocsr();cs*=c_
        sub=lambda a,b:As[a][:,b].toarray()
        L=[];S=None;Up=[];Y=[]
        for e,g in enumerate(G):                                  # block Thomas with the pressure/trace dofs as a border
            B=sub(g,g);Bp=sub(g,ip)
            if e:
                Lo=sub(g,G[e-1]);cu=np.nonzero(np.abs(Lo).max(0)>0)[0];Lo=Lo[:,cu];B-=Lo@Up[-1][cu];Bp-=Lo@Y[-1][cu];L.append((cu,Lo.astype(c64)))
            lu=sla.lu_factor(B,check_finite=False)
            if e+1<len(G): Uo=sub(g,G[e+1]);X=sla.lu_solve(lu,np.concatenate([Uo,Bp],1),check_finite=False);Up.append(X[:,:Uo.shape[1]]);Y.append(X[:,Uo.shape[1]:])
            else: Y.append(sla.lu_solve(lu,Bp,check_finite=False))
            Up_store=None;S=(S or [])+[(lu[0].astype(c64),lu[1])]
        # back-substitute border columns: Aaa^{-1} Aap
        Z=[None]*len(G);Z[-1]=Y[-1]
        for e in range(len(G)-2,-1,-1): Z[e]=Y[e]-Up[e]@Z[e+1]
        Apa=As[ip].tocsc();Sp=sub(ip,ip)
        for e,g in enumerate(G): Sp=Sp-Apa[:,g]@Z[e]
        U=[]
        for u in Up:
            cu=np.nonzero(np.abs(u).max(0)>0)[0];U.append((cu,u[:,cu].astype(c64)))
        ga=np.concatenate(G);d=dict(rs=rs,cs=cs,G=G,ip=ip,S=S,L=L,U=U,Z=np.concatenate(Z).astype(c64),ga=ga,Apa=Apa[:,ga].tocsr().astype(c64),Sp=sla.lu_factor(Sp.astype(complex)))
        sz=sum(a.nbytes for a,_ in S)+sum(a.nbytes for _,a in L+U)+d['Z'].nbytes;self.F[k]=d
        rng=np.random.default_rng(k);x=rng.standard_normal(len(rs))+1j*rng.standard_normal(len(rs));b=self.Av(k,x)
        e1=np.linalg.norm(self.solve(k,b,0)-x)/np.linalg.norm(x);e2=np.linalg.norm(self.solve(k,b)-x)/np.linalg.norm(x)
        self.log('k=%d factor %.0fs  %.0f MB  err raw %.1e refined %.1e'%(k,time.time()-t0,sz/1e6,e1,e2))
    def _s0(self,d,b):
        b=(d['rs']*b).astype(d['Z'].dtype);G=d['G'];y=[]
        for e,g in enumerate(G):
            t=b[g]
            if e: cu,Lo=d['L'][e-1];t=t-Lo@y[-1][cu]
            y.append(sla.lu_solve(d['S'][e],t,check_finite=False))
        for e in range(len(G)-2,-1,-1): cu,Uo=d['U'][e];y[e]=y[e]-Uo@y[e+1][cu]
        ya=np.concatenate(y);xp=sla.lu_solve(d['Sp'],(b[d['ip']]-d['Apa']@ya),check_finite=False).astype(d['Z'].dtype)
        x=np.empty(len(b),complex);x[d['ga']]=ya-d['Z']@xp;x[d['ip']]=xp;return d['cs']*x
    def solve(self,k,b,nit=None):
        d=self.F[k];x=self._s0(d,b)
        for _ in range(0 if not self.A0 else (self.nit+(1<k<6)) if nit is None else nit): x=x+self._s0(d,b-self.Av(k,x))
        return x
    def _s0H(self,d,g):
        g=(d['cs']*g).astype(d['Z'].dtype);G=d['G'];of=np.concatenate([[0],np.cumsum([len(q) for q in G])]);ya=g[d['ga']]
        w=sla.lu_solve(d['Sp'],g[d['ip']]-d['Z'].conj().T@ya,trans=2,check_finite=False).astype(d['Z'].dtype);ya=ya-d['Apa'].conj().T@w
        y=[ya[of[e]:of[e+1]].copy() for e in range(len(G))]
        for e in range(len(G)-1): cu,Uo=d['U'][e];y[e+1][cu]-=Uo.conj().T@y[e]
        for e in range(len(G)-1,-1,-1):
            y[e]=sla.lu_solve(d['S'][e],y[e],trans=2,check_finite=False)
            if e: cu,Lo=d['L'][e-1];y[e-1][cu]-=Lo.conj().T@y[e]
        x=np.empty(len(g),complex);x[d['ga']]=np.concatenate(y);x[d['ip']]=w;return d['rs']*x
    def solveH(self,k,b,nit=None):
        d=self.F[k];x=self._s0H(d,b)
        for _ in range(0 if not self.A0 else (self.nit+(1<k<6)) if nit is None else nit): x=x+self._s0H(d,b-self.AHv(k,x))
        return x
