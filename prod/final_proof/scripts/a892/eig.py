import numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl,sys
z=np.load('/tmp/tail/f.npz');r=z['r'];Om=float(z['Om']);nu=.04
q=3;U,s,g=[z[k].reshape(-1,q,len(r)).max(1) for k in ('U','s','g')]   # max over theta bins
Nth,Nr=U.shape;dth=2*np.pi/Nth;ri=r[1:]                                 # Dirichlet at r[0]=1, Neumann outside
U,s,g=U[:,1:],s[:,1:],g[:,1:];n=Nr-1
rm=(r[1:]+r[:-1])/2;dr=np.diff(r);vol=ri*np.r_[(dr[1:]+dr[:-1])/2,dr[-1]/2]*dth
idx=np.arange(Nth*n).reshape(Nth,n)
def mu(lam,it=25,full=False):
    al=np.ones((Nth,n))*.95;best=None
    for t in range(it):
        kap=(1-al)*lam*nu;V=-(lam*s+g+U**2/(4*al*lam*nu))
        I,J,W=[],[],[]
        kr=np.concatenate([kap[:,:1],(kap[:,1:]+kap[:,:-1])/2],1)*rm*dth/dr   # radial faces
        D=np.zeros((Nth,n));D[:,0]+=kr[:,0];D+=np.pad(kr[:,1:],((0,0),(1,0)));D+=np.pad(kr[:,1:],((0,0),(0,1)))
        kt=(kap+np.roll(kap,-1,0))/2*(vol/dth)/ri**2/dth;D+=kt+np.roll(kt,1,0)
        A=sp.coo_matrix((np.r_[(D+V*vol).ravel(),-kr[:,1:].ravel(),-kr[:,1:].ravel(),-kt.ravel(),-kt.ravel()],
          (np.r_[idx.ravel(),idx[:,1:].ravel(),idx[:,:-1].ravel(),idx.ravel(),np.roll(idx,-1,0).ravel()],
           np.r_[idx.ravel(),idx[:,:-1].ravel(),idx[:,1:].ravel(),np.roll(idx,-1,0).ravel(),idx.ravel()])),shape=(Nth*n,)*2).tocsc()
        h=sp.diags(1/np.sqrt(np.tile(vol,Nth)));Ah=(h@A@h).tocsc()
        sig=(V.min())*1.0-1
        ev,vec=sl.eigsh(Ah,k=1,sigma=sig,which='LM');ev=ev[0];ph=abs((h@vec[:,0]).reshape(Nth,n))
        if best is None or ev>best[0]: best=(ev,al.copy(),ph)
        gr=np.gradient(ph,ri,axis=1);gt=(np.roll(ph,-1,0)-np.roll(ph,1,0))/(2*dth)/ri
        new=np.clip(U*ph/(2*lam*nu*np.sqrt(gr**2+gt**2)+1e-30),.02,.9995)
        al=.6*al+.4*new
    j=np.unravel_index(np.argmax(best[2]),best[2].shape)
    return -best[0],ri[j[1]],j[0]*dth*180/np.pi,best[1]
if __name__=='__main__':
    print('pointwise lower limit without the wall: min over lam of max_x')
    for lam in [float(t) for t in sys.argv[1:]] or [1,1.5,2,2.5,3,4]:
        m,rr,th,al=mu(lam);far=(U[:,-1]**2).max()/(4*lam*nu)
        print('lam %.2f  mu %.3f -> k0 > %.2f   (ground state peaks r=%.2f th=%.0f; far-field floor %.2f)'%(lam,m,m/Om,rr,th,far/Om),flush=True)
