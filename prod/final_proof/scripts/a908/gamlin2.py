"""908: linear outer response, second version: overlapping exchange (starts at r=44 from the interior field, closure data evaluated at r=48), spline solver osg2 (exact potential tails for k>=1, so that net swirl is free),
 harmonics 0..KO.  Same row conventions as gamlin.py.   Needs PD=5 NQ=6 in the environment before import."""
import sys,os;sys.path.insert(0,'.')
import numpy as np,time
import osg2,base2
from osg2 import *
import gal_bc as gb
RST=44.;REV=48.
class Gam2:
    def __init__(s,M,basis,Kin,KO=5,hs=1.5,nxi=40,tol=1e-5,log=print):
        b=np.load('/tmp/w908/base_%s.npz'%os.environ.get('BASE','p9'));assert abs(b['rk'][0]-RST)<1e-9;s.Om=float(b['Om']);t=time.time();rk=base2.grid(hs,rmax=1e6,R0=RST);G=s.G=Outer(rk,[len(rk)-1]+[int(np.searchsorted(rk,e)) for e in base2.ENDS[:KO]],nxi=nxi,c0=float(b['c0']),Om=s.Om,log=log);s.c0=base2.interp(G,b);log('outer grid: %d lines, harmonics end at %s, unknowns %d (%.0fs)'%(G.NR,[int(rk[e]) for e in G.nend],G.N,time.time()-t))
        G.setbase(s.c0);G.factor();s.M=M;s.b=basis;s.Kin=Kin;s.tol=tol;s.cl=gb.closure_for(M,REV,50.);z=np.load('/tmp/w908/trace_g6.npz');M6=int(z['M']);s.dB=[s.cl.rows_from_omega_dOmega(k,s.Om,z['om'][k][M6-M:M6+M+1]) for k in range(KO+1)];th,_=G.bset();s.m=np.arange(-M,M+1);s.E=np.exp(1j*np.outer(th,s.m));o=np.zeros(G.N,complex);s.EI=[np.asarray(basis.eval(np.array([RST]),d))[0] for d in range(3)]
        for k in range(1,KO+1): n=G.iq[k];q=G.adj(k,1j*k*G.U[k][:n]*G.dA[:n],1j*k*G.V[k][:n]*G.dA[:n],0*G.dA[:n]);q[-1]+=1j*k*(G.dtn(k)@G.get(s.c0,k)[-1]);o[G.off[k]:G.off[k+1]]=q.ravel()
        s.dt=o;z4=np.zeros((4,2*M+1),complex);s.off0=[s.cl.rows(k,s.Om,z4,0.) for k in range(KO+1)]
        N=9;s.x=np.cos(np.pi*(np.arange(N)+.5)/N)*.6;s.th=np.pi*(np.arange(8*M)+.5)/(8*M);s.F=np.exp(-1j*np.outer(s.m,s.th));s.xi=[]
        for x in s.x:
            r=REV+x;rho=np.log(r);cc=G.c0/np.sqrt(r);tg=np.pi/cc;bb=np.log(2*tg*np.log(2*tg*max(np.log(2*tg),1)))
            for _ in range(60): bb=bb-(np.sinh(bb)/bb-tg)/((bb*np.cosh(bb)-np.sinh(bb))/bb**2)
            s.xi.append(np.clip(np.arcsinh(s.th*bb/cc)/bb,0,1))
    def trace(s,c):
        """psi,omega of the interior field on r=44, harmonics 0..KO"""
        P=[c[s.Kin:s.Kin+s.G.K+1]@e for e in s.EI];return P[0],-(P[2]+P[1]/RST-(s.m/RST)**2*P[0])
    def outer(s,psi,om,dOm,f=None):
        G=s.G;b=-dOm*s.dt
        if f is not None: b=b+f
        for k in range(G.K+1): a=G.off[k];b[a:G.off[k+1]]+=G.natural(k,s.E@om[k]).ravel();b[a:a+G.nx]=G.proj_xi(k,s.E@psi[k])
        b[:G.off[1]]=b[:G.off[1]].real;ip=lambda a,b_:np.vdot(a,b_).real;x,h=gmres(lambda v:G.solve(G.apply(v)),G.solve(b),s.tol,60,ip);s.its=len(h);s.res=h[-1];return x
    def ext(s,x,k):
        """m-coefficients of psi,psi_r,psi_rr,psi_rrr at r=48"""
        G=s.G;F=G.full(k,G.get(x,k));V=np.array([BSpline(G.tx,BSpline(G.tk[k],F,PD)(np.log(REV+a)),PD)(xi) for a,xi in zip(s.x,s.xi)]);ch=np.polynomial.chebyshev;co=ch.chebfit(s.x/.6,V,len(s.x)-1);T=np.array([ch.chebval(0.,ch.chebder(co,d) if d else co)/.6**d for d in range(4)]);sg=-1 if k%2==0 else 1;return (T@s.F.T+sg*(T@np.conj(s.F).T))/(2*len(s.th))
    def rows(s,x,D,dOm):
        KO=s.G.K;gA,gB=np.zeros((2,2*s.Kin+1,2*s.M+1),complex)
        for k in range(KO+1):
            A,B=s.cl.rows(k,s.Om,s.ext(x,k),D);A=A-s.off0[k][0];B=B-s.off0[k][1]+dOm*s.dB[k]*(k>0);gA[s.Kin+k],gB[s.Kin+k]=A,B
            if k: gA[s.Kin-k]=np.conj(A[::-1]);gB[s.Kin-k]=np.conj(B[::-1])
        return gA,gB
    def __call__(s,c,dOm,f=None):
        psi,om=s.trace(c);D=float(np.real(gb.drag_functional(s.b,c,.04,total=False)[0][s.Kin]));x=s.outer(psi,om,dOm,f);return s.rows(x,D,dOm)+(x,)
