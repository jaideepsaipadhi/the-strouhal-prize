"""909: the explicit steady wake (a909/wake9.py) put into the steady part of the orbit at the nodes of a spline grid:  psi = chi psi_num + (1-chi) psi_wake,  chi falls from 1 to 0 on Ra < r < Rb (in ln r)."""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a909')
import numpy as np
from wake9 import Wake
def wake(z): q=z['q'];return Wake(int(z['N']),q[0],{2:q[1],4:q[3]},{2:q[2],4:q[4]})
def fields(W,r,th):
    """deviation from the uniform stream: psi, u_r, u_t, omega"""
    S,T=np.sqrt(r)*np.cos(th/2),np.sqrt(r)*np.sin(th/2);l0,ls,lt,lss,ltt=W.Lall(S,T,[(0,0),(1,0),(0,1),(2,0),(0,2)]);fs,ft=W.P(S,T,1,0)+ls,W.P(S,T,0,1)+lt;return W.P(S,T,0,0)+l0,(-T*fs+S*ft)/(2*r),-(S*fs+T*ft)/(2*r),-(lss+ltt)/(4*r)
def step_erf(r,rm,be):
    """analytic cut-off  chi = erfc(be ln(r/rm))/2  and its first two derivatives with respect to r"""
    from scipy.special import erfc
    s=be*np.log(r/rm);c=.5*erfc(s);c1=-be/np.pi**.5*np.exp(-s*s);c2=-2*s*be*c1;return c,c1/r,(c2-c1)/r**2
def step(r,Ra,Rb):
    """chi(ln r) and its first two derivatives with respect to r"""
    L=np.log(Rb/Ra);x=np.clip(np.log(r/Ra)/L,0,1);c=1-x**4*(35-84*x+70*x**2-20*x**3);c1=-140*x**3*(1-x)**3/L;c2=-420*x**2*(1-x)**2*(1-2*x)/L**2;return c,c1/r,(c2-c1)/r**2
def blend(U,psi,G,z):
    """U: (u_r,u_t,om)[k] at the nodes, psi: steady stream function (with the uniform stream) of the numerical flow"""
    Ra,Rb=float(z['Ra']),float(z['Rb']);R=G.r[:,0];i=R>Ra
    if not i.any(): return U
    U=U.copy();r,th=np.broadcast_to(G.r,G.th.shape)[i],G.th[i];pw,ur,ut,om=fields(wake(z),r,th);pw=pw+r*np.sin(th);ur=ur+np.cos(th);ut=ut-np.sin(th);c,c1,c2=step_erf(r,float(z['rm']),float(z['be'])) if 'rm' in z else step(r,Ra,Rb);d=np.where(c>0,psi[i]-pw,0.)
    a,b,w=U[0,0][i].real,U[1,0][i].real,U[2,0][i].real;U[0,0][i]=c*a+(1-c)*ur;U[1,0][i]=c*b+(1-c)*ut-c1*d;U[2,0][i]=c*w+(1-c)*om+2*c1*np.where(c>0,b-ut,0.)-(c2+c1/r)*d;return U          # u_t = -psi_r ;  om = -Laplace psi
