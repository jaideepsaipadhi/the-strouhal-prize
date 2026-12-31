"""923: lower bound of the L^2 norm of the first harmonic of the computed flow U (used only to show that the solution depends on time).
 The harmonic is  2^(1/2) (psi_c cos tau + psi_s sin tau).  For each component  D(rho) = psi(rho, theta = pi) - psi(rho, theta = 0) = int_0^pi u_r r d theta , so  D^2 <= pi int_0^pi u_r^2 r^2 d theta  and
     |U_1|_2^2 >= (2/pi) sum_{c,s} int D^2 d rho .
 The splines are clamped in x, so D is a spline in rho whose coefficients are the differences of the last and the first angular coefficients ; D^2 is integrated exactly with 12 Gauss nodes per interval.  The corrections in the other files are subtracted with
 their largest coefficient.  Rounding errors are below 1e-10.      usage: first.py  (environment FLOW9)"""
import os;import numpy as np
from scipy.interpolate import BSpline
Z=[np.load(f) for f in os.environ['FLOW9'].split(',')];PD=11;x,w=np.polynomial.legendre.leggauss(12);tot=0.
for a in (1,2):
    L=[(np.log(z['rk']),(z['c'][0][:,-1,a]-z['c'][0][:,0,a]).astype(float)) for z in Z if z['c'].shape[3]>a];L=[(k,d) for k,d in L if abs(d).max()>0];k,d=max(L,key=lambda g:abs(g[1]).max());corr=sum(abs(g[1]).max() for g in L)-abs(d).max()
    k0=k[k<np.log(2600.)];s=BSpline(np.r_[[k[0]]*PD,k,[k[-1]]*PD],d,PD);h=np.diff(k0);u=k0[:-1,None]+h[:,None]*(1+x)/2;I=float((s(u)**2*w*h[:,None]/2).sum());n=max(I**.5-corr*(k0[-1]-k0[0])**.5-1e-10,0);tot+=2/np.pi*n*n;print('component %s: int D^2 d rho = %.6f ; corrections at most %.1e'%(('cos','sin')[a-1],I,corr))
print('|U_1|_2 >= %.4f'%(tot**.5*(1-1e-9)))
