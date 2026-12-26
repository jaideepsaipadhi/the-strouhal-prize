import sys;sys.path.insert(0,'.')
from gmode import *
M=Modes('glob');g,w=np.polynomial.legendre.leggauss(6);kn=np.log(M.rk);rho=(kn[:-1,None]+np.diff(kn)[:,None]*(g+1)/2).ravel();wr=(np.diff(kn)[:,None]*w/2).ravel();r=np.exp(rho);G=geo(rho,M.xi);dA=wr[:,None]*M.wx*G[0]**2*G[2]*2
for i in (0,1,5,19):
    q=[(.04*(2 if k else 1)*abs(M.om(i,k,r,G=G))**2*dA) for k in range(M.KH+1)];print('mode',i,'V-norm %.6f'%sum(a.sum() for a in q),' by harmonic',[round(float(a.sum()),3) for a in q],' share r<48: %.3f'%sum(a[r<48].sum() for a in q))
rq=np.linspace(2,47,300);o,d=M.fourier(1,1,rq,176);h=1e-3;op,_=M.fourier(1,1,rq+h,176);om,_=M.fourier(1,1,rq-h,176);print('radial derivative check',abs((op-om)/(2*h)-d)[:,5:-5].max()/abs(d).max(),' tail |m|>150',abs(o[:26]).max()/abs(o).max())
