"""914: moves harmonic 0 of the coarse correction file C into the fine file Y of harmonic 0 (interpolation at the Greville points of Y).   move0.py C Y COUT YOUT"""
import sys;_a=sys.argv[1:];sys.argv=['x'];from absorb import *
c=dict(np.load(_a[0]));y=dict(np.load(_a[1]))
def tb(q): kn=np.log(q['rk']);nx=int(q['nxi']);t=np.r_[[kn[0]]*PD,kn,[kn[-1]]*PD].astype(LD);tx=np.r_[[0]*PD,np.arange(nx+1),[nx]*PD].astype(LD)/nx;return t,tx,nx
t,tx,nx=tb(y);T,TX,NX_=tb(c);n=len(t)-PD-1;g=np.array([t[i+1:i+PD+1].sum()/PD for i in range(n)]);g[0]=t[0];g[-1]=t[-1];gx=np.array([tx[i+1:i+PD+1].sum()/PD for i in range(nx+PD)])[1:-1];C=c['c'][0][:,:,0].astype(LD);ins=g<=T[-1];V=np.zeros((n,len(gx)),LD);V[ins]=full(T,PD,g[ins])@C@full(TX,PD,gx)[:,1:-1].T
D=solve(full(tx,PD,gx)[:,1:-1],solve(full(t,PD,g),V).T).T;D[:2]=0;print('moved: largest value %.2e , at the first two splines %.1e'%(abs(V).max(),abs(D[:2]).max()));e=int(np.where(abs(y['c'][0][:,:,0]).max(1)>0)[0].max())+1;y['c']=y['c'].copy();y['c'][0][:,:,0]+=D.astype(float);y['c'][0][e:]=0;c['c']=c['c'].copy();c['c'][0][:,:,0]=0;np.savez(_a[2],**c);np.savez(_a[3],**y)
