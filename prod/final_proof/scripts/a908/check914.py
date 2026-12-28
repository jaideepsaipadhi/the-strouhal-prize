"""914, check of the representation: rows of the discrete equations computed twice.
   (a) orb9.py: weak form  int N.z + nu int om om_z  with the spline test functions (file ROWS written with ROWOUT) ; (b) here: strong form  int int g zeta d rho dx  + the terms on the axis, from the nodal values of rig9.py.
   env as for rig9.py ; usage: check914.py KLIST ROWS"""
import sys,os;KS=[int(v) for v in sys.argv[1].split(',')];ROWS=sys.argv[2];sys.argv=['x'];from rig9 import *
rk=np.load(os.environ['MESH']);RM=float(os.environ['RMAX']);kn=np.log(rk);kn=kn[:int(np.argmin(abs(rk-RM)))+1];ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')}
for k in ends: ends[k]=float(rk[int(np.argmin(abs(rk-ends[k])))])
O=Orbit(os.environ['FILES'].split(','),kn,ends);O.geometry(os.environ.get('GEOC'));gr,gm,er,out,ff,fc=O.stage1(KS,0,O.NE,0.38316070181439055+O.w);q=np.load(ROWS);F=q['F'];log('Om',0.38316070181439055+O.w,float(q['O']));h=np.diff(kn);nxm=O.nxi;wx=np.tile(w_,nxm)/(2*nxm)
RT,EA,EL=[a.astype(float) for a in O.T[:3]]
for i,k in enumerate(KS):
    G=next(g for g in O.G if any((c+1)//2==k for c in g['comp']));B=G['BR'][0].astype(float);jx=G['jx'];nx=G['NX']-PD;C=np.zeros((G['NX'],nxm*m));Cx0=np.zeros(G['NX']);Cx1=np.zeros(G['NX'])
    for n in range(nxm): C[jx[n]:jx[n]+PD+1,n*m:n*m+m]=G['BX'][0][n].astype(float).T
    Cx0[0],Cx0[1]=-PD*nx,PD*nx;Cx1[-2],Cx1[-1]=-PD*nx,PD*nx                                             # derivatives of the clamped splines at the ends
    g=gr[i]+1j*gm[i];R=np.zeros((G['NR'],G['NX']),complex);ax=O.ax[i]
    for e in range(O.NE):
        i0=G['i0'][e]
        if i0<0: continue
        w=(w_*h[e]/2)[:,None];t0=1/(RT[e,:,2]+RT[e,:,7]*RT[e,:,12]);gg=RT[e,:,12];t1=1/(RT[e,:,2]+RT[e,:,7]*gg*np.cosh(gg));v=((g[e*m:e*m+m]*wx)@C.T);a=ax[e*m:e*m+m]
        if k%2==0: v=v-np.outer(a[:,0]*t0,Cx0)+np.outer(a[:,1]*t1,Cx1)
        else: v[:,0]+=a[:,0];v[:,-1]-=a[:,1]
        R[i0:i0+PD+1]+=(B[e]*w).T@v
    n=nx+PD-2;j=np.r_[-1,np.arange(n),-1] if k%2==0 else np.r_[0,np.arange(n),n-1];Q=np.zeros((G['NR'],n),complex)
    for a in range(G['NX']):
        if j[a]>=0: Q[:,j[a]]+=R[:,a]
    H=F.shape[2]//2;ic=sorted({(c+1)//2 for g_ in O.G if g_ is G for c in g_['comp']}).index(k);X=F[:,:,2*ic]-1j*F[:,:,2*ic+1];lo,hi=2,int(np.argmin(abs(G['ks']-np.log(O.R[k]))));s=slice(lo,hi);c=(X[s].conj()*Q[s]).sum()/(abs(X[s])**2).sum()
    log('k=%d: largest row %.2e ; factor between the two computations %.10f %+.1ei ; largest difference %.1e'%(k,abs(X[s]).max(),c.real,c.imag,abs(Q[s]-c.real*X[s]).max()))
