import numpy as np,time,steadyom,orbit
X=np.load('orbit_Re50_64x32_R100_K3.npy'); print(X.shape, X[-3:])
t=time.time(); a,psi,om,D0,_=steadyom.solve(64,32,100.,50.,verbose=False,amap=0.75); print('solve',time.time()-t,a.n)
phi=np.load('orbit_Re50_phi_64x32_R100.npy')
orbit.K=3; t=time.time(); r=orbit.resid(a,X,X[2*a.n*1+a.n:4*a.n]@phi.conj(),phi); print('resid',time.time()-t,np.abs(r).max(), r[-3:])
n=a.n
for b in range(8):
    s=r[b*n:(b+1)*n].reshape(64,32); i=np.unravel_index(np.abs(s).argmax(),s.shape); print(b,np.abs(s).max(),i, np.abs(s[1:-1]).max())
