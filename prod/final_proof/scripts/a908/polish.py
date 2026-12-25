"""908: cheap polishing of the g6 orbit.  delta = -A_g1 [ F(ubar) tested on the g1 rows ; closure defect g_new - g(ubar) ] (coarse inverse, one pass), ubar <- ubar + delta.
 The error left by Newton on g6 is large-scale (|k|<=3, |m|<=32), where the coarse solver is accurate to about 1 per cent.
 usage: polish.py ORBIT_IN GFILE ORBIT_OUT        env: g1 (SPEC etc. unset)"""
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1';IN,GF,OUTF=sys.argv[1:4];sys.argv=['zd.py','13','26','0'];sys.path.insert(0,'../a894')
src=open('../a894/zd.py').read();src=src[:src.index("P2=np.repeat")];exec(compile(src,'zd','exec'))      # defines M,D,F,X,Y,Wd (deflated preconditioned operator): do not overwrite these names
import gal_bc as gb
SPEC6='12,11,272,%d,G8:2:44:1,Z8.0:96';nu_=.04;zz=np.load(IN);cb=zz['c'];K6=(cb.shape[0]-1)//2;Om_=float(zz['Om']);C6=gc._core_for(SPEC6%1);M6=C6.M;C1=S.C;M1=S.M;ti=C1.basis.trace_idx;rq,wq=np.asarray(C1.rq),np.asarray(C1.wq);K1=13;m6=np.arange(-M6,M6+1)[None,:,None];kv=1j*np.arange(-K6,K6+1)[:,None,None]
def rhs(cb,Om_,g):
    t=time.time();Rk=np.zeros((K1+1,2*M1+1,C1.n),complex);mid=slice(M6-M1,M6+M1+1);up=slice(K6,K6+K1+1)
    for s in range(0,len(rq),16):
        r=rq[s:s+16];ri=1/r;ps=[np.einsum('kmj,qj->kmq',cb,np.asarray(C6.basis.eval(r,d)),optimize=True) for d in range(4)];ur,ut=1j*m6*ps[0]*ri,-ps[1];z=-(ps[2]+ps[1]*ri-m6**2*ps[0]*ri**2);z1=-(ps[3]+ps[2]*ri-ps[1]*ri**2-m6**2*ps[1]*ri**2+2*m6**2*ps[0]*ri**3)
        for a,q in zip((ur,ut,z,z1),C6.base_fields(r)): a[K6]+=q[1]          # C6 is built with K=1
        p1,p2=gf.product(z,ut,K1,M1,real=True),gf.product(z,ur,K1,M1,real=True);Fr=(Om_*kv*ur+nu_*1j*m6*z*ri)[up,mid]-p1[K1:];Ft=(Om_*kv*ut-nu_*z1)[up,mid]+p2[K1:];Ar,At=C1.test_fields(r);w=2*np.pi*r*wq[s:s+16]
        Rk+=np.einsum('mrj,kmr->kmj',Ar.conj(),Fr*w,optimize=True)+np.einsum('mrj,kmr->kmj',At.conj(),Ft*w,optimize=True)
    T=gb.trace_coeffs(C6.basis,cb,48.);T=np.array([T[K6+k].T for k in range(K6+1)]);T[0]+=gb._base_trace(48.,M6);Dg=float(np.real(gb.drag_functional(C6.basis,cb,nu_)[0][K6]));cl6=gb.closure_for(M6,48.,50.);Kg=int(g['K']);q=np.zeros(S.N,complex);dA=np.zeros((2,K1+1))
    for k in range(K1+1):
        x_=Rk[k].copy();v=x_[M1,ti[0]];x_[:,ti[0]]=0;x_[M1,ti[0]]=v;x_[:,ti[1]]=0;q[S.sl(k)]=-S.mulH(S.V,cl(k),x_);A_,B_=cl6.rows(k,Om_,T[k],Dg);ga,gb_=(g['gA'][Kg+k],g['gB'][Kg+k]) if k<=Kg else (0*A_,0*B_);s=cl(k);o=S.o[s]
        for i,(tt,d) in enumerate(((ti[0],ga-A_),(ti[1],gb_-B_))):
            e=d[mid].copy()
            if i==0: e[M1]=0
            dA[i,k]=np.linalg.norm(e);q[S.off[k]+o[tt]:S.off[k]+o[tt+1]]=S.V[s][tt].conj().T@e
    q[S.sl(0)]=q[S.sl(0)].real;log('rows %.0fs ; closure defects A '%(time.time()-t)+' '.join('%.0e'%v for v in dA[0,:9])+' | B '+' '.join('%.0e'%v for v in dA[1,:9]));return q
g=np.load(GF);q=rhs(cb,Om_,g);d=np.concatenate([X_.Pinv(q),[0.]]);h0=nr(d);t=time.time();s,dx=run(M(d),D,F,True);log('size of the preconditioned residual %.3e ; correction |delta| %.3e dOm %.2e (%.0fs)'%(h0,nr(dx),dx[-1].real,time.time()-t));dc=S.coef(dx[:-1])
# transfer delta from the g1 to the g6 radial basis (L2 + H2 least squares on the g6 quadrature)
r6,w6=np.asarray(C6.rq),np.asarray(C6.wq);E6=[np.asarray(C6.basis.eval(r6,d)) for d in range(3)];E1=[np.asarray(C1.basis.eval(r6,d)) for d in range(3)];sc=np.sqrt(w6)[:,None];A=np.concatenate([e*sc for e in E6]);Bm=np.concatenate([e*sc for e in E1]);Tm,*_=np.linalg.lstsq(A,Bm,rcond=1e-13);log('transfer defect %.1e'%(np.linalg.norm(A@Tm-Bm)/np.linalg.norm(Bm)))
c2=cb.copy();c2[K6-K1:K6+K1+1,M6-M1:M6+M1+1]+=np.einsum('kmj,ij->kmi',dc,Tm,optimize=True);np.savez(OUTF,c=c2,Om=Om_+dx[-1].real);log('written '+OUTF);log('ALLDONE')
