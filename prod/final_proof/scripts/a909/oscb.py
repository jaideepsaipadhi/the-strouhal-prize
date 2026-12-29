"""917: guaranteed bounds of the flow on every cell of cell3.py (same cells, same polynomials and distances as there).
   For each cell:  A2, B2 = bounds of the mean squares (over a period) of |u~| and |grad u~| (Frobenius) of the oscillating part, square roots ; sS = the same for its strain ; Sm = max |S| , Um = max |U| (all times) ;
   and for the steady part:  |U_1 - 1| , |U_2| , |d_y U_1| , |S_0| ; So = max |S - S_0| , Sj = sum over l >= j of the norms of the l-th harmonic of S as multiplication operators (j = 2,..,6) .
 usage: as for cell3.py (environment of cells.sh):  oscb.py s hfac OUT [REFINE]"""
import sys;from cell3 import *
def patchmax(V,n1,n2,NX,NY):
    """V (q, NX, NY): values at Chebyshev points of quantities that are suprema of linear functionals of polynomials of degrees n1, n2 -> upper bound of the maximum over the box (interpolation error (pi n/N)^2 F/8, F <= grid maximum / cosines ; as in Cells3.tailmax)"""
    F=V.max((1,2));return F*(1+1e-6)/np.cos(np.pi*n1/(2*NX))/np.cos(np.pi*n2/(2*NY))
if __name__=='__main__':
    sd,hf,OUT=int(sys.argv[1]),float(sys.argv[2]),sys.argv[3];rk,thg,CE=setup(sd,E_('RA',1),E_('RB',48),hf);t0=time.time();out=[];nf=max(NFS);g=leggauss(nf)[0];pw=np.array([-1.,-1,0,0,0,1,1]);NX,NY,NT=[int(v) for v in os.environ.get('NGR','96,96,96').split(',')];ch=lambda N:np.cos(np.pi*(np.arange(N)+.5)/N);X_,Y_=ch(NX),ch(NY);RR=[float(v) for v in os.environ.get('RR','0,1e99').split(',')]
    LX,LY=legvander(X_,nf-1),legvander(Y_,nf-1);t=2*np.pi*np.arange(NT)/NT;T=np.ones((2*KB+1,NT))
    for k in range(1,KB+1): T[2*k-1],T[2*k]=2**.5*np.cos(k*t),2**.5*np.sin(k*t)
    for j in range(len(rk)-1):
        ra,rb,th=rk[j],rk[j+1],thg[j]
        if not RR[0]<=ra<RR[1]: continue
        x0,h1=np.log(ra),np.log(rb/ra);nc=len(th)-1;rF=np.exp(x0+h1*(g+1)/2);BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];cf=CE.coef(BF);er,_=CE.FE(x0,x0+h1,th,cf);r=np.exp(x0+h1*(X_+1)/2)[:,None]
        for n in range(nc):
            f=np.einsum('qi,sj,fkij->fkqs',LX,LY,cf[n][:5,:2*KB+1],optimize=True);f[:2]*=r;e=er[n].copy();e[:2]*=rb;tt=th[n]+(th[n+1]-th[n])*(Y_+1)/2;c,s=np.cos(tt),np.sin(tt);pt,pr=f[1],f[0]                       # Psi_theta/r , Psi_r  (fields of base: Psi_r, Psi_th/r, Psi_rr, (Psi_th/r)_r, Psi_thth/r^2+Psi_r/r)
            q=f[:,1:]**2;A2=np.sqrt((q[0]+q[1]).sum(0));B2=np.sqrt((q[2]+q[4]+2*q[3]).sum(0));sS=np.sqrt((q[3]+.25*(f[4,1:]-f[2,1:])**2).sum(0));m_=f[:,0]                            # sum over the time functions = mean square
            u1=c*m_[1]*0+(s*m_[0]+c*m_[1])-1;u2=-(c*m_[0]-s*m_[1]);u1y=s*s*m_[2]+2*c*s*m_[3]+c*c*m_[4];S0=np.sqrt(m_[3]**2+.25*(m_[4]-m_[2])**2)
            Sm=np.zeros((NX,NY));Um=Sm.copy()
            G=np.tensordot(f.transpose(0,2,3,1),T,1);Sm=np.sqrt(G[3]**2+.25*(G[4]-G[2])**2).max(-1)/np.cos(np.pi*KB/NT);Um=np.hypot(G[0],G[1]).max(-1)/np.cos(np.pi*KB/NT)
            G=G-m_[:,:,:,None];So=np.sqrt(G[3]**2+.25*(G[4]-G[2])**2).max(-1)/np.cos(np.pi*KB/NT);V=np.stack([A2,B2,sS,Sm,Um,abs(u1),abs(u2),abs(u1y),S0,So]+[np.sqrt(2*((f[3,2*l-1:2*l+1]**2).sum(0)+.25*((f[4,2*l-1:2*l+1]-f[2,2*l-1:2*l+1])**2).sum(0))) for l in range(1,KB+1)]);b=patchmax(V,nf+5,nf+9,NX,NY);eu=np.hypot(e[0],e[1]);eg=np.sqrt(e[2]**2+e[4]**2+2*e[3]**2);b=np.r_[b[:10],[b[10+j-1:].sum() for j in (6,2,3,4,5)]]*(1+1e-6)+np.array([2**.5*eu,2**.5*eg,2**.5*eg,eg,eu,eu,eu,eg,eg,2*eg]+[eg]*5)+1e-9
            out.append(np.r_[ra,rb,th[n],th[n+1],b])
        if j%10==0: log('r=%.4g  cells %d  (%.0fs)'%(ra,len(out),time.time()-t0))
    np.savez(OUT,t=np.array(out),names='ra rb th0 th1 A2 B2 sS Sm Um u1 u2 u1y S0 So S6 S2 S3 S4 S5');log('done %d cells %.0fs'%(len(out),time.time()-t0))
