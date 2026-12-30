"""916 par. 5: guaranteed error of the replacement of the functionals by polynomials on the cells (cell3.py), including the harmonics that are left out.
   S = 2 sum_i beta_i sum_cells q_i^2 r^2 |cell|  ( q_i >= |nu chi om_i - polynomial| , amplitudes summed over the harmonics )   must satisfy   S <= kappa KFU eta nu ,  kappa = 1e-3 .
 Between r = R2 = 3000.56 and 10147 the cut-off chi is a polynomial of degree 5 in ln r on every strip.  So chi om_i - I(chi om_i) = f - I f with f = chi (om_i - P) for every polynomial P of degree NM-6 in ln r and NM-1 in theta (I: interpolation at the NM x NM Gauss points) ;
 and the square root of the mean square of f - I f over the cell is at most 2 sup |f| , because the Gauss rule is exact for |I f|^2 .  Only mean squares enter S .
 here P is the interpolation of om_i at (NM-5) x NM Gauss points.     usage: in the environment of a stage of the cells:  python3 mode8.py s hfac OUT"""
import sys;from cell3 import *
import flowerr
from flow9 import Spl
if __name__=='__main__':
    sd,hf,OUT=int(sys.argv[1]),float(sys.argv[2]),sys.argv[3];rk,thg,CE=setup(sd,E_('RA',1),E_('RB',48),hf);RR=[float(v) for v in os.environ.get('RR','0,1e99').split(',')];MF=CE.fun;nM=MF.n;t0=time.time();CHK_=[float(v) for v in np.load(os.environ['MODES9'].split(',')[0])['chi']];R2=CHK_[0]*(1-1e-9);KB_=flowerr.KM
    FE=CE.FE;O=FE.O;T=list(O.T)
    for a in (9,11,12): T[a]=0*T[a]                                                  # no explicit parts, no base flow
    fl=[np.load(f) for f in os.environ['MODES9'].split(',')];X=[]
    for z in fl:
        ks=[int(k) for k in z['ks']];cm=[a for k in ks for a in ((0,) if k==0 else (2*k-1,2*k))];c=z['c'][:nM].astype(float);C=np.zeros((nM,)+c.shape[1:3]+(max(cm)+1,));C[...,cm]=c;X.append((z,C))
    MO=flowerr.FlowErr.__new__(flowerr.FlowErr);MO.kn=FE.kn;MO.K2=FE.K2;Ob=O.__class__.__new__(O.__class__);Ob.__dict__.update(O.__dict__);MO.O=Ob;Ob.T=T;Ob.G=[]
    dct=lambda z,c:dict(c=c[None],rk=z['rk'],nxi=z['nxi'],PD=z['PD'],rc=z['rc'],w=np.zeros(1))
    base_=[Ob.group(dct(z,abs(C).max(0)+1e-30*(abs(C).max((0,1,2))>0))) for z,C in X]                                                # tables of the knots, all components
    log('modes: %d, groups %s (%.0fs)'%(nM,[(list(g['comp']),g['NR']) for g in base_],time.time()-t0));LAM=2.;S=np.zeros((len(rk)-1,nM));V=np.linalg.inv(legvander(leggauss(NM)[0],NM-1));g=leggauss(NM)[0];W=1e99
    use=[j for j in range(len(rk)-1) if RR[0]<=rk[j]<RR[1] and np.log(rk[j])<MF.b];EXT={};N3=NM-5;V3=np.linalg.inv(legvander(leggauss(N3)[0],N3-1));g3=leggauss(N3)[0]
    chi=lambda r:(lambda x:1-x**3*(10-15*x+6*x*x))(np.clip(np.log(r/CHK_[0])/np.log(CHK_[1]/CHK_[0]),0,1))
    DCH={j:((1-chi(rk[j+1])) if rk[j]<CHK_[0] else chi(rk[j]) if rk[j+1]>CHK_[1] else 0.) if rk[j+1]>R2 else None for j in use}                    # a strip that contains an end of the cut-off: chi differs from the polynomial 1 or 0 by at most this
    log('strips in the range of the cut-off: '+' '.join('%.5g-%.5g:%.1e'%(rk[j],rk[j+1],DCH[j]) for j in use if DCH[j] is not None))
    for j in use:                                                                    # the harmonics above K1 that the cells carry (the same rule as in cell3.py)
        ra,rb,th=rk[j],rk[j+1],thg[j];h1=np.log(rb/ra);H=2*K1F(ra)+1;Hx=H if CART else max(H,min(2*KMF(ra)+1,MF.H));EXT[j]=[np.zeros(0,int)]*(len(th)-1)
        if Hx>H:
            for n in range(len(th)-1): h2=th[n+1]-th[n];L=MF(np.repeat(np.exp(np.log(ra)+h1*(g+1)/2),NM),np.tile(th[n]+h2*(g+1)/2,NM),Hx).reshape(NM,NM,6,Hx,nM)[:,:,0];EXT[j][n]=extra(L,H,MF.beta,rb*rb*h1*h2)
    log('strips %d ; harmonics above K1 carried: %s (%.0fs)'%(len(use),sorted(set(tuple(int(v) for v in e) for j in use for e in EXT[j])),time.time()-t0));NBM=int(os.environ.get('NBM','5'))
    for i0 in range(0,nM,NBM):
        bt=np.arange(i0,min(nM,i0+NBM));GR=[]                                         # a few modes at a time (memory)
        for i in bt:
            gs=[]
            for (z,C),g_ in zip(X,base_): g_=dict(g_);g_['D'],g_['DE']=Ob.derivs(C[i],[int(a) for a in g_['comp']],g_['t'],int(z['nxi']));gs.append(g_)
            GR.append(gs)
        SP=[(ix,Spl(z['c'][bt].astype(float),z['rk'],int(z['nxi']),int(z['PD']),[k for k in z['ks'] for _ in ((0,) if k==0 else (0,1))])) for (ix,_),z in zip(MF.S,fl)];mx=0.
        for j in use:
            ra,rb=rk[j],rk[j+1];th=thg[j];nc=len(th)-1;x0,x1=np.log(ra),np.log(rb);h1=x1-x0;H=2*K1F(ra)+1;rho=x0+h1*(g+1)/2;R=np.exp(rho);q=np.zeros((nc,len(bt)));cf=np.zeros((len(bt),nc,7,2*KB_+1,NM,NM))
            tt=np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])
            if DCH[j] is not None:
                rho3=x0+h1*(g3+1)/2;R3=np.exp(rho3);P=np.zeros((2,len(bt),MF.H,N3,nc*NM))
                for ix,Sp in SP: p=Sp.polar(rho3,np.tile(tt,(N3,1)));P[0][:,ix]+=(p[2]-p[0])/R3[:,None]**2;P[1][:,ix]+=(p[4]+p[0])/R3[:,None]**2
                for n in range(nc):
                    for a in (0,1): cf[:,n,(2,4)[a],:1,:N3]=np.einsum('ai,bj,mhij->mhab',V3,V,P[a,...,n*NM:(n+1)*NM][:,:1],optimize=True)
            else:
                tt=np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)]);P=np.zeros((2,len(bt),MF.H,NM,nc*NM))
                for ix,Sp in SP: p=Sp.polar(rho,np.tile(tt,(NM,1)));P[0][:,ix]+=(p[2]-p[0])/R[:,None]**2;P[1][:,ix]+=(p[4]+p[0])/R[:,None]**2
                for n in range(nc):
                    us=np.r_[np.arange(min(H,MF.H)),EXT[j][n]].astype(int)
                    for a in (0,1): cf[:,n,(2,4)[a]][:,us]=np.einsum('ai,bj,mhij->mhab',V,V,P[a,...,n*NM:(n+1)*NM][:,us],optimize=True)
            for i in range(len(bt)):
                Ob.G=GR[i];e,a=MO(x0,x1,th,cf[i]);q[:,i]=nu*(e[:,2]+e[:,4])*(1. if DCH[j] is None else LAM)+(nu*LAM*DCH[j]*(a[:,2]+a[:,4]+e[:,2]+e[:,4]) if DCH[j] else 0.)
                mx=max(mx,(q[:,i]/(nu*a[:,(2,4)].max())).max())
            S[j,bt]=2*MF.beta[bt]*(q**2*(rb*rb*h1*np.diff(th))[:,None]).sum(0)
        Sj=S[:,bt].sum(1);jm=int(Sj.argmax());log('modes %d..%d: S %.2e , largest strip %.1e at r=%.4g ; largest error / largest |om| in a strip %.1e ; total so far %.2e  %.0fs'%(bt[0],bt[-1],Sj.sum(),Sj[jm],rk[jm],mx,S.sum(),time.time()-t0))
    log('S = %.3e ; allowed kappa KFU eta nu = %.3e'%(S.sum(),1e-3*KFU*ETA*nu));np.savez(OUT,S=S,rk=rk)
