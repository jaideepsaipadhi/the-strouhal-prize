"""912: a posteriori bound for the residual of the orbit of orb9.py from the vorticity equation at points (no test space).
   F(z) = int rho_k psi_z ,  rho_k = [ d_t om + u.grad om - nu Lap om ]_k .   F vanishes on the splines of the group, so only psi - Pi psi counts, and by the approximation constant of splines
   |F(z)| <= C ( | h1^2 rho | + | h2^2 rho | ) |grad z| ,  h1, h2 = physical sides of the mesh cells, C -> 1/pi^2 for a uniform mesh.   Printed:  est^2 = sum_k int C^2 (h1^4 + h2^4) |rho_k|^2 / (eta nu).
 usage: est9.py KSET nxi hs       env as for orb9.py: START (the file of these harmonics on this mesh), OTH, WAKE, KENDS, mesh ; KS beyond the file: harmonics that are not in the orbit (h = mesh of this run) are bounded by |rho|/sqrt(C0) instead"""
import sys,os;_a=sys.argv[1:];sys.argv=['orb9.py',_a[0],_a[1],_a[2],'0','/dev/null'];os.environ.setdefault('KB','1');os.environ.pop('EPS',None);exec(open('orb9.py').read().split("if __name__=='__main__':\n    Q0=")[0])
Q0=np.load(os.environ['WAKE'])['q'].astype(float);d=np.zeros((G.NR,nx,2*KC+1));w=0.
if os.environ.get('START'): s_=np.load(os.environ['START']);assert np.allclose(s_['rk'],rk) and int(s_['nxi'])==nxi;m_=min(d.shape[2],s_['c'].shape[3]);d[:,:,:m_]=s_['c'][0][:,:,:m_];w=float(s_['w'][0])
Fd={k:G.full(0 if k%2==0 else 1,cplx(d,k)) for k in KS if k<=KC and abs(d[:,:,max(0,2*k-1):2*k+1]).max()>0}
g_x=np.polynomial.legendre.leggauss(NQ)[0]                                             # differentiation matrix on the Gauss nodes of [-1,1]
W_=np.array([1/np.prod(g_x[i]-np.delete(g_x,i)) for i in range(NQ)]);DM=np.array([[W_[j]/W_[i]/(g_x[i]-g_x[j]) if i!=j else 0. for j in range(NQ)] for i in range(NQ)]);DM-=np.diag(DM.sum(1))
kn_=np.log(rk);hr=np.diff(kn_);hx=1/nxi;ETA_,C0_=.3,.002;ED=[1,2,4,10,20,30,44,60,80,100,150,200,300,450,700,1200,2200,1e4,1e5,1e6,1e7];tot={k:np.zeros((len(ED)-1,4)) for k in KS};mx={k:0. for k in KS}
for e0 in range(0,ne,CHK_):
    e1=min(ne,e0+CHK_);n_=e1-e0;s=slice(e0*NQ,e1*NQ);V,w_,_=total(e0,e1,Fd,Q0);O=Om+w_+w
    def dr(f): return (np.einsum('ij,ejs->eis',DM,f.reshape(n_,NQ,-1))*(2/hr[e0:e1])[:,None,None]).reshape(f.shape)
    def dx(f): return np.einsum('ij,anj->ani',DM,f.reshape(-1,nxi,NQ)).reshape(f.shape)*2/hx
    w0_=[V[2,k] for k in range(KX+1)];wr=[dr(f) for f in w0_];wx=[dx(f) for f in w0_];ox=[G.a1[s]*b for b in wx];orr=[-(G.a0[s]*a+G.a2[s]*b) for a,b in zip(wr,wx)]            # om_theta/r , om_r
    H1=(rk[e0:e1]*hr[e0:e1])[:,None];r=G.r[s,0];h1=np.repeat(rk[e0:e1]*hr[e0:e1],NQ)[:,None];h2=G.r[s]*G.tx_[s]*hx;dA=G.dA[s]*2;C=1/np.pi**2;ie=np.clip(np.searchsorted(ED,r,side='right')-1,0,len(ED)-2)
    for k in KS:
        rho=1j*k*O*w0_[k] if k<=KX else np.zeros_like(w0_[0])
        if k<=KX: rho=rho+nu*(G.w1[s]*dr(wr[k])+G.w2[s]*dx(wr[k])+G.w3[s]*dx(wx[k])+G.w4[s]*wx[k])
        for l in range(-KX,KX+1):
            h=k-l
            if abs(h)<=KX: rho=rho+gg(V[0],l)*gg(orr,h)+gg(V[1],l)*gg(ox,h)
        a=abs(rho)**2*dA*(2 if k else 1);q=lambda h:np.minimum(C*C*h**4/(ETA_*nu),h**2/(np.pi**2*C0_)) if k else C*C*h**4/(ETA_*nu)      # |psi - Pi psi| <= (h/pi)^2 |D^2 psi|  or, for k > 0,  <= (h/pi) |grad psi|
        b=np.stack([((q(h1)+q(h2))*a).sum(1),(q(h1)*a).sum(1),a.sum(1),(q(h2)*a).sum(1)],1);np.add.at(tot[k],ie,b);mx[k]=max(mx[k],abs(rho).max())
S=0.
for k in KS:
    t=tot[k];S+=t[:,0].sum();log('k=%2d: estimate %.2e (radial %.2e, angular %.2e) ; |rho|_2 %.1e, max %.1e ; radial and angular part by r '%(k,t[:,0].sum()**.5,t[:,1].sum()**.5,t[:,3].sum()**.5,t[:,2].sum()**.5,mx[k])+' '.join('%g:%.0e|%.0e'%(p,v**.5,u**.5) for p,v,u in zip(ED,t[:,1],t[:,3]) if v>0))
log('estimate for these harmonics: %.3e'%S**.5)
