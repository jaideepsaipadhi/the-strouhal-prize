import sys,io,contextlib
src=open('/tmp/tail/fields.py').read();src=src[:src.index("ur=phys(")]
NR=int(sys.argv[2]) if len(sys.argv)>2 else 200
sys.argv=['x',str(NR)]+sys.argv[1:2]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
import scipy.sparse as sp,scipy.sparse.linalg as sl,time
nu=.04;Nq=int(os.environ.get('NQ','120'));q=Nth//Nq
def cphys(F):
    G=np.zeros((Nt,Nth,Nr),complex)
    for i,kk in enumerate(k): G[kk%Nt][m[0,:,0]%Nth]=F[i]
    return (np.fft.ifft2(G,axes=(0,1))*Nt*Nth).astype(np.complex64)
F5=[im*p0*ri,-p1,im*(p1*ri-p0*ri**2),-p2,-m**2*p0*ri**2+p1*ri] if False else None
p0,p1,p2=P;im=1j*m
F5=[im*p0*ri,-p1,im*(p1*ri-p0*ri**2),-p2,-m**2*p0*ri**2+p1*ri]
def comb(lam,rho):
    # complex-shifted field A+iB; needed combos: A-lam B (advect, rotation) and lam A+B (strain)
    w=(rho**k.astype(float))[:,None,None];out=[]
    f=[cphys(X*w) for X in F5]
    amb=[z.real-lam*z.imag for z in f];sym=[lam*z.real+z.imag for z in f[2:]]
    U=np.sqrt(amb[0]**2+amb[1]**2).max(0);rot=abs(amb[3]-amb[4])/2;st=np.sqrt(sym[0]**2+((sym[1]+sym[2])/2)**2)
    Q=(st+rot).max(0)
    return U.reshape(Nq,q,Nr).max(1),Q.reshape(Nq,q,Nr).max(1)
dth=2*np.pi/Nq;rr=r[1:];n=Nr-1;rm=(r[1:]+r[:-1])/2;dr=np.diff(r);vol=rr*np.r_[(dr[1:]+dr[:-1])/2,dr[-1]/2]*dth
idx=np.arange(Nq*n).reshape(Nq,n)
def mu(lam,rho,it=int(os.environ.get('IT','30')),al0=None):
    U,Qp=comb(lam,rho);Ub=U[:,1:];Qp=Qp[:,1:];al=np.minimum(.97,Ub/(2*lam*nu*1.2)) if al0 is None else al0.copy();al=np.clip(al,.02,.97);best=None
    for t in range(it):
        kap=(1-al)*lam*nu;V=-(Qp+Ub**2/(4*al*lam*nu))
        kr=np.concatenate([kap[:,:1],(kap[:,1:]+kap[:,:-1])/2],1)*rm*dth/dr
        D=kr.copy();D[:,:-1]+=kr[:,1:]
        kt=(kap+np.roll(kap,-1,0))/2*(vol/dth)/rr**2/dth;D=D+kt+np.roll(kt,1,0);nb=np.roll(idx,-1,0)
        A=sp.coo_matrix((np.r_[(D+V*vol).ravel(),-kr[:,1:].ravel(),-kr[:,1:].ravel(),-kt.ravel(),-kt.ravel()],
          (np.r_[idx.ravel(),idx[:,1:].ravel(),idx[:,:-1].ravel(),idx.ravel(),nb.ravel()],np.r_[idx.ravel(),idx[:,:-1].ravel(),idx[:,1:].ravel(),nb.ravel(),idx.ravel()])),shape=(Nq*n,)*2).tocsc()
        h=sp.diags(1/np.sqrt(np.tile(vol,Nq)));ev,vec=sl.eigsh((h@A@h).tocsc(),k=16,sigma=V.min()-.5,which='LM')
        o=np.argsort(ev);ev=ev[o];PH=(h@vec[:,o]).T.reshape(len(ev),Nq,n);ph=abs(PH[0])
        if best is None or ev[0]>best[0]: best=(ev[0],al.copy(),ph.copy())
        T=max((ev[-1]-ev[0])/3,1e-3);wt=np.exp(-(ev-ev[0])/T)
        S0=np.tensordot(wt,PH**2,1);gr=np.gradient(PH,rr,axis=2);gt=(np.roll(PH,-1,1)-np.roll(PH,1,1))/(2*dth)/rr
        S1=np.tensordot(wt,gr**2+gt**2,1);tg=np.clip(Ub*np.sqrt(S0+1e-12*S0.max())/(2*lam*nu*np.sqrt(S1+1e-12*S1.max())),.02,.97)
        be=.35/(1+t/12);al=np.exp((1-be)*np.log(al)+be*np.log(tg))
    j=np.unravel_index(np.argmax(best[2]),best[2].shape)
    return -best[0],rr[j[1]],j[0]*dth*57.3,Ub[:,-1].max()**2/(4*lam*nu),best
if __name__=='__main__':
    for rho in [float(t) for t in sys.argv[2].split(',')]:
        for lam in [float(t) for t in os.environ.get('LAM','2,3,4,5').split(',')]:
            t0=time.time();M_,a_,b_,far,_=mu(lam,rho);print('rho %.2f lam %.1f k0 > %.2f  (peak r %.2f th %.0f, far floor %.2f) %.0fs'%(rho,lam,M_/Om,a_,b_,far/Om,time.time()-t0),flush=True)
