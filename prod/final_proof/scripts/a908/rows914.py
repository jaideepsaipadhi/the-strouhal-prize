"""914: rows of the discrete equations of harmonic 0 from nodal values in extended precision (iterative refinement of orb9.py).   env as for rig9.py (LDB=1) ; usage: rows914.py OUT [CMP]
   the group is the file ZF ; OUT is read by orb9.py with ROWIN ; CMP: rows of orb9.py for the same flow (only to compare)"""
import sys,os;OUT=sys.argv[1];CMP=sys.argv[2] if len(sys.argv)>2 else None;sys.argv=['x'];from rig9 import *
rk=np.load(os.environ['MESH']);RM=float(os.environ['RMAX']);kn=np.log(rk);kn=kn[:int(np.argmin(abs(rk-RM)))+1];ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')}
for k in ends: ends[k]=float(rk[int(np.argmin(abs(rk-ends[k])))])
O=Orbit(os.environ['FILES'].split(','),kn,ends);O.geometry(os.environ.get('GEOC'));t0=time.time();Om=0.38316070181439055+O.w;gr,gm,er,out,ff,fc=O.stage1([0],0,O.NE,Om);log('stage 1 (%.0fs)'%(time.time()-t0));h=np.diff(kn);nxm=O.nxi;wx=np.tile(w_,nxm)/(2*nxm);RT=O.T[0].astype(float)
G=O.G[1];assert list(G['comp'])==[0];B=G['BR'][0].astype(float);jx=G['jx'];nx=G['NX']-PD;C=np.zeros((G['NX'],nxm*m));Cx0=np.zeros(G['NX']);Cx1=np.zeros(G['NX'])
for n in range(nxm): C[jx[n]:jx[n]+PD+1,n*m:n*m+m]=G['BX'][0][n].astype(float).T
Cx0[0],Cx0[1]=-PD*nx,PD*nx;Cx1[-2],Cx1[-1]=-PD*nx,PD*nx;g=gr[0];ax=O.ax[0].real;R=np.zeros((G['NR'],G['NX']));kg=np.log(np.load(os.environ['ZF'])['rk']);jg=np.searchsorted(kg,kn[:-1],side='right')-1
tb=G['t'];Ball=basis(tb,PD,jg+PD,kn[:-1],kn[1:],s_).astype(float)                                                 # all cells of the group mesh, also where its coefficients vanish
for e in range(O.NE):
    i0=jg[e];w=(w_*h[e]/2)[:,None];gg=RT[e,:,12];t0_=1/(RT[e,:,2]+RT[e,:,7]*gg);t1=1/(RT[e,:,2]+RT[e,:,7]*gg*np.cosh(gg));v=((g[e*m:e*m+m]*wx)@C.T);a=ax[e*m:e*m+m];v=v-np.outer(a[:,0]*t0_,Cx0)+np.outer(a[:,1]*t1,Cx1);R[i0:i0+PD+1]+=(Ball[e]*w).T@v
F=2*R[:,1:-1];
if CMP:
    X=np.load(CMP)['F'][:,:,0];s=slice(2,X.shape[0]-3);c=(X[s]*F[s]).sum()/(X[s]**2).sum();log('comparison: factor %.8f , largest row %.2e , largest difference %.1e'%(c,abs(X[s]).max(),abs(F[s]-X[s]).max()))
np.savez(OUT,F=F[:,:,None],O=Om);r=np.exp(np.array([tb[i+1:i+PD+1].mean() for i in range(G['NR'])]));log('rows: '+' '.join('%g:%.0e'%(lo,abs(F[(r>=lo)&(r<hi)&(np.arange(len(r))>=2)&(np.arange(len(r))<len(r)-2)]).max()) for lo,hi in zip((1,3,10,30,100,300,1000,3000,8000),(3,10,30,100,300,1000,3000,8000,1e9))))
