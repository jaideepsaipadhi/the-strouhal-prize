"""908: interface rows g=(gA,gB) at r=48 from an outer solution: psi_r, om_r taken from the exterior.  usage: gext.py TAG [compare]"""
import sys;sys.path.insert(0,'../a894');sys.path.insert(0,'.')
import numpy as np,os
from osg import Outer
from scipy.interpolate import BSpline
def load(tag,log=lambda *a:None):
    b=np.load('/tmp/w908/base_%s.npz'%tag);G=Outer(b['rk'],list(b['nend']),nxi=int(b['nxi']),c0=float(b['c0']),Om=float(b['Om']),log=log);return G,b['c']
def ext(G,c,k,M,nth=None):
    """m-coefficients (4,2M+1) of psi,psi_r,om,om_r (exterior side) on r=R0; om via T derivatives"""
    n=nth or 8*M;th=np.pi*(np.arange(n)+.5)/n;T=G.traces(k,G.get(c,k),th);m=np.arange(-M,M+1);s=-1 if k%2==0 else 1
    # extend by parity to the full circle and project on e^{im th}
    E=np.exp(-1j*np.outer(m,th));return (T@E.T+s*(T@np.conj(E).T))/(2*n)
if __name__=='__main__':
    from common import *
    import gal_bc as gb
    tag=sys.argv[1];z=np.load('/tmp/w908/trace_g6.npz');M,R=int(z['M']),float(z['R']);G,c=load(tag);m=np.arange(-M,M+1);cl=gb.closure_for(M,R,50.);g7=np.load('../../data/session_894/coupling/s7_gout.npz');g4=gb._GFILE;D=float(g7['D']);K7=int(g7['K']);s=np.zeros(2*M+1,complex);s[M+1],s[M-1]=1/2j,-1/2j
    for k in range(G.K+1):
        T=ext(G,c,k,M);Ti=z['T'][k];oi,ori=z['om'][k],z['omr'][k];o,or_=gb.omega_from_psi(T,R,M);nn=lambda a:np.linalg.norm(a)
        print('k %d: |psi-psi_in| %.1e |om-om_in| %.1e (of %.1e, %.1e) ; jumps |[psi_r]| %.2e of %.1e  |[om_r]| %.2e of %.1e'%(k,nn(T[0]-Ti[0]),nn(o-oi),nn(Ti[0]),nn(oi),nn(T[1]-Ti[1]),nn(Ti[1]),nn(or_-ori),nn(ori)))
        X=T.copy()
        if k==0: X[0]+=R*s;X[1]+=s
        A,B=cl.rows(k,G.Om,X,D);a7,b7=g7['gA'][K7+k],g7['gB'][K7+k];a4,b4=g4['gA'][g4['K']+k],g4['gB'][g4['K']+k];nz=m!=0
        print('     new g against W (s7): rowA %.1e of %.1e, rowB %.1e of %.1e ; W against the g used by the orbit: rowA %.1e rowB %.1e ; new against that: %.1e %.1e'%(nn((A-a7)[nz]),nn(a7[nz]),nn(B-b7),nn(b7),nn((a7-a4)[nz]),nn(b7-b4),nn((A-a4)[nz]),nn(B-b4)))
