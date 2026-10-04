from cg257 import *
Lb, hf, rho = 0.3, 0.1, 0.1; n = 1400
Rm = np.hypot(Lb, rho); edges = np.concatenate([[0], Rm*np.geomspace(1e-5, 1, 40)])
rr=[];wr=[]
for lo,hi in zip(edges[:-1],edges[1:]):
    xs,ws=np.polynomial.legendre.leggauss(24); rr.append((hi-lo)/2*xs+(hi+lo)/2); wr.append((hi-lo)/2*ws)
rr=np.concatenate(rr); wr=np.concatenate(wr)
th=(np.arange(n)+0.5)*2*np.pi/n; R,T=np.meshgrid(rr,th); WR=np.meshgrid(wr,th)[0]
X=R*np.cos(T); Y=R*np.sin(T); dA=WR*R*2*np.pi/n
c,cx,cy,lap=cutoff(X,Y,Lb,hf,rho,.5,.5); qx,qy=-X,-Y
k=np.sin(3*qx+.3)*np.cos(5*qy+.2); kx=3*np.cos(3*qx+.3)*np.cos(5*qy+.2); ky=-5*np.sin(3*qx+.3)*np.sin(5*qy+.2)
L0k=kx+34*nu*k
_,Px,Py,Pxx,Pxy,Pyy=derivs(X,Y)
gx=np.sum(Px*c*L0k*dA)+np.sum(k*(Px*(-cx+nu*lap)+2*nu*(Pxx*cx+Pxy*cy))*dA)
gy=np.sum(Py*c*L0k*dA)+np.sum(k*(Py*(-cx+nu*lap)+2*nu*(Pxy*cx+Pyy*cy))*dA)
print(gx,gy)
