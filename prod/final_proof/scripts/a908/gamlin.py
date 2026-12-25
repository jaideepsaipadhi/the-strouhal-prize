"""908: linear outer response  Gamma: (interior perturbation c, dOm) -> closure data (gA,gB) at r=48, by the outer spline solver about the converged outer flow.
 row conventions: gA = R psi_r + |m| psi - R ssrc D', gB = row B(ext trace) + dOm d_Omega B(base trace), exactly what the interior Jacobian X.J subtracts."""
import sys;sys.path.insert(0,'.')
import numpy as np,time
from gext import load,ext
import gal_bc as gb
class Gam:
    def __init__(s,tag,M,basis,Kin,tol=1e-4,log=print):
        s.G,s.c0=load(tag,log);s.G.setbase(s.c0);s.G.factor();s.M=M;s.b=basis;s.Kin=Kin;s.tol=tol;s.log=log;z=np.load('/tmp/w908/trace_g6.npz');M6=int(z['M']);s.R=float(z['R']);s.cl=gb.closure_for(M,s.R,50.);s.Om=s.G.Om
        s.dB=[s.cl.rows_from_omega_dOmega(k,s.Om,z['om'][k][M6-M:M6+M+1]) for k in range(s.G.K+1)];th,_=s.G.bset();s.E=np.exp(1j*np.outer(th,np.arange(-M,M+1)));G=s.G;o=np.zeros(G.N,complex)
        for k in range(1,G.K+1): n=G.iq[k];o[G.off[k]:G.off[k+1]]=G.adj(k,1j*k*G.U[k,:n]*G.dA[:n],1j*k*G.V[k,:n]*G.dA[:n],0*G.dA[:n]).ravel()
        s.dt=o;z4=np.zeros((4,2*M+1),complex);s.off0=[s.cl.rows(k,s.Om,z4,0.) for k in range(G.K+1)]
    def ip(s,a,b): return np.vdot(a,b).real
    def outer(s,psi,om,dOm,f=None):
        """psi,om: (K+1,2M+1) trace coefficients; f: optional forcing rows (already tested)"""
        from osg import gmres
        G=s.G;b=-dOm*s.dt
        if f is not None: b=b+f
        for k in range(G.K+1): a=G.off[k];b[a:G.off[k+1]]+=G.natural(k,s.E@om[k]).ravel();b[a:a+G.nx]=G.proj_xi(k,s.E@psi[k])
        b[:G.off[1]]=b[:G.off[1]].real;x,h=gmres(lambda v:G.solve(G.apply(v)),G.solve(b),s.tol,60,s.ip);s.its=len(h);s.res=h[-1];return x
    def rows(s,x,D,dOm):
        gA,gB=np.zeros((2,2*s.Kin+1,2*s.M+1),complex);s.Text=[]
        for k in range(s.G.K+1):
            T=ext(s.G,x,k,s.M);A,B=s.cl.rows(k,s.Om,T,D);A=A-s.off0[k][0];B=B-s.off0[k][1]+dOm*s.dB[k]*(k>0);gA[s.Kin+k],gB[s.Kin+k]=A,B;s.Text.append(T)
            if k: gA[s.Kin-k]=np.conj(A[::-1]);gB[s.Kin-k]=np.conj(B[::-1])
        return gA,gB
    def trace(s,c):
        T=gb.trace_coeffs(s.b,c,s.R);Tk=[T[s.Kin+k].T for k in range(s.G.K+1)];om=[gb.omega_from_psi(t,s.R,s.M)[0] for t in Tk];return np.array([t[0] for t in Tk]),np.array(om)
    def __call__(s,c,dOm,f=None):
        psi,om=s.trace(c);D=float(np.real(gb.drag_functional(s.b,c,.04,total=False)[0][s.Kin]));x=s.outer(psi,om,dOm,f);return s.rows(x,D,dOm)+(x,)
