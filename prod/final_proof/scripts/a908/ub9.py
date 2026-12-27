"""913: an upper bound for the residual of the orbit by two integrations.
   F(zeta) = int int g zeta d rho dx ,  g = rho_k r^2 Theta_x (rho_k = residual of the vorticity equation), x-lines Theta(rho,x).  g = (1-P) g + P g ,  P = L^2(d rho) projection on the radial splines of the harmonic.
   (1-P) g = d_rho^2 R1 at fixed x ;  P g d x = d_theta^2 R2 d theta at fixed rho ;  S1 , S2 = antiderivatives of R1 (rho), R2 (theta).  Then with v = n + Theta_rho t , a = X_rho rho / r
     F(zeta) = int M : D^2 zeta dA + E ,   M = R1/Theta_x v x v - S1/Theta_x sym(a x v) + R2 t x t + S2 sym(n x t) ,   E = - int int S1 r a3 . grad zeta d rho dx + int int S2 zeta_theta d rho d theta   (small)
   and |F| <= |M|_2 |grad z|_2 + (bound of E).    usage: ub9.py KSET nxi hs      env as for est9.py ; prints the bound for eta nu |grad z|^2 + C0 |z~|^2 """
import sys,os;_a=sys.argv[1:];sys.argv=['orb9.py',_a[0],_a[1],_a[2],'0','/dev/null'];os.environ.setdefault('KB','1');os.environ.pop('EPS',None);exec(open('orb9.py').read().split("if __name__=='__main__':\n    Q0=")[0])
from scipy.linalg import cholesky_banded,cho_solve_banded
Q0=np.load(os.environ['WAKE'])['q'].astype(float);d=np.zeros((G.NR,nx,2*KC+1));w=0.;t1=time.time()
if os.environ.get('START'): w=startfile(d)
Fd={k:G.full(0 if k%2==0 else 1,cplx(d,k)) for k in KS if k<=KC and abs(d[:,:,max(0,2*k-1):2*k+1]).max()>0}
g_x,g_w=np.polynomial.legendre.leggauss(NQ);W_=np.array([1/np.prod(g_x[i]-np.delete(g_x,i)) for i in range(NQ)]);DM=np.array([[W_[j]/W_[i]/(g_x[i]-g_x[j]) if i!=j else 0. for j in range(NQ)] for i in range(NQ)]);DM-=np.diag(DM.sum(1))
IV=np.linalg.inv(np.polynomial.legendre.legvander(g_x,NQ-1));LI=np.array([np.polynomial.legendre.legint(np.eye(NQ)[j],lbnd=-1) for j in range(NQ)]);JM=np.polynomial.legendre.legval(g_x,LI.T).T@IV                        # JM[q,j]: integral from -1 to node q of the j-th Lagrange polynomial
kn_=np.log(rk);hr=np.diff(kn_);hx=1/nxi;ETA_,C0_=.3,.002;ED=[1,2,4,10,20,30,44,60,80,100,150,200,300,450,700,1000,1300,2000,2600,4000,1e4,1e5,1e6,1e7];res={k:np.zeros(G.th.shape,complex if k else float) for k in KS}
def dr_(f,e0,e1): n_=e1-e0;return (np.einsum('ij,ejs->eis',DM,f.reshape(n_,NQ,-1))*(2/hr[e0:e1])[:,None,None]).reshape(f.shape)
def dx_(f): return np.einsum('ij,anj->ani',DM,f.reshape(-1,nxi,NQ)).reshape(f.shape)*2/hx
def cumx(f,s=1.):
    """integral over x from 0 at the nodes (array [lines, nodes]) and the total"""
    v=(f*s).reshape(f.shape[0],nxi,NQ)*hx/2;t=v@g_w;return (v@JM.T+np.concatenate([np.zeros((f.shape[0],1),t.dtype),np.cumsum(t,1)[:,:-1]],1)[:,:,None]).reshape(f.shape),t.sum(1)
def cumr(f,E_):
    """integral over rho from the wall at the nodes (first E_ elements) and the total"""
    v=f[:E_*NQ].reshape(E_,NQ,-1)*(hr[:E_]/2)[:,None,None];t=np.einsum('q,eqs->es',g_w,v);o=np.zeros_like(f);o[:E_*NQ]=(np.einsum('ij,ejs->eis',JM,v)+np.concatenate([np.zeros((1,)+t.shape[1:],t.dtype),np.cumsum(t,0)[:-1]])[:,None]).reshape(E_*NQ,-1);return o,t.sum(0)
fe={};LM1=np.array([np.prod((-1-np.delete(g_x,j))/(g_x[j]-np.delete(g_x,j))) for j in range(NQ)])                        # Lagrange polynomials at the left end of an element
for e0 in range(0,ne,CHK_):
    e1=min(ne,e0+CHK_);s=slice(e0*NQ,e1*NQ);V,w_,_=total(e0,e1,Fd,Q0);O=Om+w_+w;dr=lambda f:dr_(f,e0,e1);w0_=[V[2,k] for k in range(KX+1)];wr=[dr(f) for f in w0_];wx=[dx_(f) for f in w0_];ox=[G.a1[s]*b for b in wx];orr=[-(G.a0[s]*a+G.a2[s]*b) for a,b in zip(wr,wx)]
    for k in KS:                                                                       # radial flux of vorticity of harmonic k on the circle where its splines end
        ee_=int(np.argmin(abs(rk-KEN[k]))) if k in KEN else -1
        if k and e0<=ee_<e1: q=slice((ee_-e0)*NQ,(ee_-e0+1)*NQ);fe[k]=LM1@sum(gg(V[0],l)[q]*gg(V[2],k-l)[q] for l in range(-KX,KX+1) if abs(k-l)<=KX)
    for k in KS:
        rho=1j*k*O*w0_[k]+nu*(G.w1[s]*dr(wr[k])+G.w2[s]*dx_(wr[k])+G.w3[s]*dx_(wx[k])+G.w4[s]*wx[k])
        for l in range(-KX,KX+1):
            h=k-l
            if abs(h)<=KX: rho=rho+gg(V[0],l)*gg(orr,h)+gg(V[1],l)*gg(ox,h)
        res[k][s]=(rho if k else rho.real)*G.r[s]**2*G.tx_[s]
log('residual at %d x %d nodes (%.0fs)'%(*G.th.shape,time.time()-t1));
if os.environ.get('SAVEG'): np.savez(os.environ['SAVEG'],**{'g%d'%k:res[k] for k in KS});sys.exit()
_,_,Tx_,Txx_,Tr_,_,Trr_=G.geo(G.rho,G.xi);S=0.;an,at=1-Tr_**2,2*Tr_+Trr_;d_=lambda f:np.concatenate([dr_(f[e0*NQ:min(ne,e0+CHK_)*NQ],e0,min(ne,e0+CHK_)) for e0 in range(0,ne,CHK_)]);a3n,a3t=an+d_(an)-at*Tr_,at+d_(at)+an*Tr_;lr=np.maximum(G.rho,.3)[:,None]
B0=G.B[0];wq=np.repeat(hr,NQ)*np.tile(g_w,ne)/2;ix=np.arange(ne)[:,None]+np.arange(PD+1);ev=lambda c:np.einsum('eqa,eas->eqs',B0,c[ix],optimize=True).reshape(-1,G.ns);wx_=np.tile(g_w,nxi)*hx/2;ab=np.zeros((PD+1,G.NR))
for a in range(PD+1): [np.add.at(ab[c],np.arange(ne)+a,(B0[:,:,a]*B0[:,:,a+c]*wq.reshape(ne,NQ)).sum(1)) for c in range(PD+1-a)]
for k in KS:
    g=res.pop(k);e1_=int(np.argmin(abs(rk-KEN[k]))) if k in KEN else G.NR-2;lo,hi=2,e1_;E_=e1_ if k in KEN else ne                                    # splines lo..hi-1 ; the last one ends at the knot e1_
    bb=np.zeros((G.NR,G.ns),g.dtype)
    for a in range(PD+1): np.add.at(bb,np.arange(ne)+a,np.einsum('eq,eqs->es',B0[:,:,a]*wq.reshape(ne,NQ),g.reshape(ne,NQ,-1)))
    A=ab[:,lo:hi].copy()
    for c in range(1,PD+1): A[c,hi-lo-c:]=0
    p=np.zeros_like(bb);p[lo:hi]=cho_solve_banded((cholesky_banded(A,lower=True),True),bb[lo:hi]);n1=E_*NQ;g1=g-ev(p);g1[n1:]=0;dE=[]
    q1,T1_=cumr(g1,E_);q0,T0_=cumr(q1,E_);wt=wq[:n1];x_=G.rho[:n1];m0,m1,m2=wt.sum(),wt@x_,wt@x_**2;s0,s1=wt@q0[:n1],(wt*x_)@q0[:n1];be=(m0*s1-m1*s0)/(m0*m2-m1**2);al=(s0-be*m1)/m0;R1=q0;R1[:n1]-=al+np.outer(x_,be);R1[n1:]=0;S1,tS=cumr(R1,E_);S1[:n1]-=tS;del q1
    re_=np.log(rk[E_]);wo=wq[n1:];e1=T1_-be+((wo@g[n1:] if len(wo) else 0.) if k==0 else -np.exp(re_)*G.geo(np.array([re_]),G.xi)[2][0]*fe[k]);e0_=T0_-al-be*re_-((wo*(G.rho[n1:]-re_))@g[n1:] if (len(wo) and k==0) else 0.)      # what is left at the end of the harmonic:  int ( e1 zeta - e0 zeta_rho ) dx  on the circle r = rk[E_]
    Re=rk[E_];ge_=G.geo(np.array([re_]),G.xi);Txe,the,ve=ge_[2][0],ge_[1][0],np.sqrt(1+ge_[4][0]**2);wx1=np.tile(g_w,nxi)*hx/2                                 # trace on the half circle:  int |grad zeta|^2 ds <= Tc^2 (norm on the half plane)^2
    Tc=(C0_*ETA_*nu)**-.25 if k else (4*Re*np.log(2*Re)*(1+np.log(2*Re))/(ETA_*nu))**.5;ms_=(e1@wx1);endp=(2*(2 if k else 1))**.5*Tc*((abs(e1)*np.sqrt(np.minimum(the,np.pi-the)*Re))@wx1+np.sqrt((abs(e0_)**2*ve**2*Re/Txe)@wx1));log('     end r = %.1f: |e1| %.1e, |e0| %.1e, mean of e1 %.1e'%(Re,abs(e1).max(),abs(e0_).max(),abs(ms_)))
    # the spline part of p (zero up to quadrature errors of the solver) is split off: its dual norm on the spline space
    jj=(G.je if k%2==0 else G.jo);Cr=np.zeros((nx,G.ns))
    for a in range(G.NX):
        if jj[a]>=0: Cr[jj[a]]+=G.Cx[0][a]
    sc=(p*wx_)@Cr.T;p=p-np.linalg.solve((Cr*wx_)@Cr.T,sc.T).T@Cr;f_=np.zeros((G.NR,nx),g.dtype);f_[lo:hi]=((bb[lo:hi]*wx_)@Cr.T)*2;kl,Ab=bandnorm(k,2*C0_ if k else 0.,2*ETA_*nu);a_=lo*nx;N_=hi*nx;ab_=Ab[:,a_:N_].copy();del Ab
    for i in range(1,kl+1): ab_[i,N_-a_-i:]=0
    y_=cho_solve_banded((cholesky_banded(ab_,lower=True,overwrite_ab=True,check_finite=False),True),f_.ravel()[a_:N_],check_finite=False);dsp=max((f_.ravel()[a_:N_].conj()@y_).real*(2 if k else 1),0.)**.5;del ab_
    d1,_=cumx(p);D1=ev(d1);D1[n1:]=0;R2,tt=cumx(D1,Tx_)                                                                  # d_theta R2 = int p dx  (zero at both ends for odd k), R2 = 0 at both ends (even k)
    if k%2==0: R2=R2-tt[:,None]*G.th/np.pi
    else: R2=R2-(cumx(R2,Tx_)[1]/np.pi)[:,None]
    S2,_=cumx(R2,Tx_);S2=S2 if k%2 else S2-(cumx(S2,Tx_)[1]/np.pi)[:,None]                                                             # S2 = 0 at both ends (odd k) , mean 0 (even k)
    # M = m_nn n n + m_nt (n t + t n)/2 ... :  components of the symmetric tensor
    iT=1/Tx_;Mnn=(R1-S1*an)*iT;Mtt=(R1*Tr_**2-S1*at*Tr_)*iT;Mnt=(R1*Tr_-.5*S1*(an*Tr_+at))*iT;fac=(2 if k else 1)*2/(ETA_*nu);W=wq[:,None]*G.wx[None]*G.r**2*Tx_*fac;t11=((abs(Mnn)**2+abs(Mtt)**2+2*abs(Mnt)**2)*W).sum(1);t22=((abs(R2)**2+.5*abs(S2)**2)*W).sum(1);tt_=((abs(Mnn)**2+abs(Mtt+R2)**2+2*abs(Mnt+.5*S2)**2)*W).sum(1)
    we=wq[:,None]*G.wx[None]*(2 if k else 1)*2/(C0_ if k else ETA_*nu)*(1. if k else (2*lr*G.r)**2);er=(np.sqrt((abs(S1)**2*(a3n**2+a3t**2)*iT*we).sum())+np.sqrt((abs(S2)**2*Tx_*we).sum()))
    ie=np.clip(np.searchsorted(ED,G.r[:,0],side='right')-1,0,len(ED)-2);tb=np.zeros((len(ED)-1,3));[np.add.at(tb[:,c],ie,t) for c,t in enumerate((t11,t22,tt_))];tot=tb[:,2].sum()**.5;S+=(tot+er+dsp+endp)**2
    log('k=%2d: upper bound %.2e = main part %.2e (radial %.2e, angular %.2e) + remainder %.1e + spline part %.1e + end %.1e ; by r '%(k,tot+er+dsp+endp,tot,tb[:,0].sum()**.5,tb[:,1].sum()**.5,er,dsp,endp)+' '.join('%g:%.0e|%.0e'%(p_,a**.5,b**.5) for p_,a,b in zip(ED,tb[:,0],tb[:,1]) if a+b>0));del g,g1,q0,R1,R2,S1,S2,D1
log('upper bound for these harmonics: %.3e  (%.0fs)'%(S**.5,time.time()-t1))
