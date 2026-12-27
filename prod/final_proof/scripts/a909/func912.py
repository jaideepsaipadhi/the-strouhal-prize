"""912: the functionals on the abstract part:  C_e = max { sum_i c_i beta_i^(1/2) e_i(J z) : |c| <= 1, |z|_+ <= 1 } , e_i(v) = nu int om_i om_v = nu int grad om_i . grad chi  (v = J z = curl chi, v = 0 on the wall).
 It enters the energy identity of v = J z0 through  g(v) = f(v) - 2 sum c_i beta_i^(1/2) e_i(v).
 usage: func912.py K nxi hs RM - 1      env as for const9.py, MODES FCUT CERT (list with beta)"""
import sys,os;HERE=os.path.dirname(os.path.abspath(__file__));exec(open(HERE+'/const9.py').read().split("if __name__=='__main__':")[0].replace("os.path.abspath(__file__)","os.path.abspath(sys.argv[0])"))
import resmaps;from scipy.interpolate import make_interp_spline
sys.path.insert(0,HERE+'/../a908');from gmode import Modes as GM
if __name__=='__main__':
    t0=time.time();BF_={}
    def mp(e):
        s=slice(e*NQ,(e+1)*NQ);r=G.r[s,0];th=G.th[s]
        if e not in BF_: BF_[e]=base(r,th).reshape(7,KB+1,-1)
        return resmaps.maps(m,np.repeat(r,th.shape[1]),th.ravel(),BF_[e],H)
    def Rpt(e): return mp(e)[0]
    element=band(Rpt);fac,cf,neg,_=factor();log('K %d, r<%g: |z|_+^2 factorised, negative pivots %d (must be 0)  (%.0fs)'%(K,RM,neg,time.time()-t0))
    CL=np.load(os.environ['CERT'],allow_pickle=True);be=np.sqrt(CL['beta']);n_=len(be);Md=GM(os.environ.get('MODES','f5'));R=G.r[:,0];rho=np.log(R);ns=G.th.shape[1];t_=1/tx_;KM_=min(Md.KH,m.KM);NC=2*KM_+1
    def grads(I_):
        """rho- and theta-derivatives of the vorticities of the modes in the list I_, real time functions"""
        Wr=np.zeros((len(I_),NC)+G.th.shape,np.float32);Wt=Wr.copy()
        for l,i in enumerate(I_):
            for k in range(KM_+1):
                w=Md.om(i,k,R,xi=G.xi)
                if abs(w).max()==0: continue
                dr=make_interp_spline(rho,w,k=5,axis=0).derivative()(rho);dx=make_interp_spline(G.xi,w,k=5,axis=1).derivative()(G.xi);dt=t_*dx;dr=dr-tr_*dt
                for D_,O in ((dr,Wr),(dt,Wt)):
                    if k==0: O[l,0]=D_.real
                    else: O[l,2*k-1]=2**.5*D_.real;O[l,2*k]=-2**.5*D_.imag
        return Wr,Wt
    g=np.zeros((n_,NL+PD+1,nb));dd=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2))
    BT=int(os.environ.get('BATCH','9'))
    for i0 in range(0,n_,BT):
      I_=list(range(i0,min(n_,i0+BT)));Wr,Wt=grads(I_);nn=len(I_)
      for e in range(ne):
        s=slice(e*NQ,(e+1)*NQ);cr,ct=[a[:,:NC] for a in mp(e)[1][:2]];w=(G.dA[s]/G.r[s]**2*2).ravel();q=np.einsum('inp,p,pnfb->ipfb',Wr[:,:,s].reshape(nn,NC,-1),w,cr,optimize=True)+np.einsum('inp,p,pnfb->ipfb',Wt[:,:,s].reshape(nn,NC,-1),w,ct,optimize=True);q=nu*q.reshape(nn,NQ,nxi,NQ,6,H)
        t=1/tx_[s];tr,txx,trx,trr=tr_[s],txx_[s],trx_[s],trr_[s];z=0*t;o=z+1
        A=np.array([[z,z,(-tr**2*t**3*txx+(2*tr*t*trx-trr)*t),o,-2*tr*t,tr**2*t**2],[z,z,(-t**2*trx+tr*t**3*txx),z,t,-tr*t**2],[z,z,-t**3*txx,z,z,t*t],[z,o,-tr*t,z,z,z],[z,z,t,z,z,z],[o,z,z,z,z,z]]).reshape(6,6,NQ,nxi,NQ);bt=G.B[:,e]
        for n in range(nxi):
            D=np.stack([np.einsum('qi,sj->qsij',bt[a],G.C[c,n],optimize=True) for a,c in dd],0).reshape(6,NQ*NQ,(PD+1)**2);Bs=np.einsum('fgp,gpv->pfv',A[:,:,:,n].reshape(6,6,-1),D,optimize=True);v=np.einsum('ipfb,pfv->ivb',q[:,:,n].reshape(nn,NQ*NQ,6,H),Bs,optimize=True).reshape(nn,-1);ix=CI[n];ok=ix>=0
            for i in range(nn): np.add.at(g[i0+i].ravel(),e*nb+ix[ok],v[i][ok])
    g=g[:,:NL];g[:,:2]=0;X=np.array([solve(fac,cf,g[i]) for i in range(n_)]);P=np.einsum('iab,jab->ij',g,X[:,:NL]);P=.5*(P+P.T)*be[:,None]*be;lam=np.linalg.eigvalsh(P)[::-1];log('C_e = %.3f   (singular values %s)   (%.0fs)'%(lam[0]**.5,' '.join('%.2f'%v for v in np.sqrt(np.maximum(lam[:8],0))),time.time()-t0))
