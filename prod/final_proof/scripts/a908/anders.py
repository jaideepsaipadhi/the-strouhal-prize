"""908: one Anderson step for the closure data: g_new = g_b - alpha (g_b - g_a), alpha minimising |r_b - alpha (r_b - r_a)|, r = g_ext - g_in.  usage: anders.py ORB_a G_a ORB_b G_b OUT"""
import sys;sys.path.insert(0,'../a894')
from common import *
import gal_bc as gb
oa,ga,ob,gb_,out=sys.argv[1:6];M=272;R=48.;cl=gb.closure_for(M,R,50.);C=gc._core_for(SPEC%1);m=np.arange(-M,M+1);A=np.load(ga);B=np.load(gb_);K=int(A['K']);D=float(A['D'])
def own(f):
    z=np.load(f);c=z['c'];k0=(c.shape[0]-1)//2;Om=float(z['Om']);T=gb.trace_coeffs(C.basis,c,R);a=np.zeros((2,K+1,2*M+1),complex)
    for k in range(K+1): Tk=T[k0+k].T.copy()+(gb._base_trace(R,M) if k==0 else 0);a[0,k],a[1,k]=cl.rows(k,Om,Tk,D);a[0,k,M]=0
    return a
ge=lambda z:np.array([z['gA'][K:],z['gB'][K:]]);xa,xb=own(oa),own(ob);ra,rb=ge(A)-xa,ge(B)-xb;ra[0,:,M]=rb[0,:,M]=0;lo=abs(m)<16;w=np.r_[1.,2*np.ones(K)][:,None]
for k in range(4): print('k%d low orders: |r_a| %.1e |r_b| %.1e, cos %.3f'%(k,np.linalg.norm(ra[0,k,lo]),np.linalg.norm(rb[0,k,lo]),np.vdot(ra[0,k,lo],rb[0,k,lo]).real/np.linalg.norm(ra[0,k,lo])/np.linalg.norm(rb[0,k,lo])))
dr=(rb-ra)[0][:,lo];f=lambda K_:float((w[K_]*(dr[K_].conj()*rb[0][K_][:,lo]).real).sum()/(w[K_]*abs(dr[K_])**2).sum());al=f(slice(0,2));print('alpha from k=0,1: %.3f ; k=0 alone %.3f ; k=1 alone %.3f ; predicted remaining |r| k=1: %.1e, k=0: %.1e'%(al,f(slice(0,1)),f(slice(1,2)),np.linalg.norm((rb-al*(rb-ra))[0,1,lo]),np.linalg.norm((rb-al*(rb-ra))[0,0,lo])))
gA,gB=B['gA']-al*(B['gA']-A['gA']),B['gB']-al*(B['gB']-A['gB']);np.savez(out,gA=gA,gB=gB,K=K,M=M,Om=B['Om'],D=D)
