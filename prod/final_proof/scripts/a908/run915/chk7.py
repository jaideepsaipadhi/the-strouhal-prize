# the part of g that is a spline in rho: coefficients p as functions of theta on some lines ; its double integral in x
from scipy.linalg import solveh_banded
exec(open('/tmp/w915/chk3.py').read().split("g,ax,G=run(PAR[I0].copy());")[0])
g,ax,G=run(PAR[I0].copy());NR=G['NR'];B0=G['BR'][0].astype(float);h=np.diff(kn);ab=np.zeros((PD+1,NR));b=np.zeros((NR,M2));i0=G['i0'][:NE]
for e in range(NE):
    Bw=B0[e]*(w_*h[e]/2)[:,None];Q=Bw.T@B0[e];b[i0[e]:i0[e]+PD+1]+=Bw.T@g[e*m:e*m+m]
    for c in range(PD+1): ab[c,i0[e]:i0[e]+PD+1-c]+=np.diag(Q,-c)
lo,hi=i0[0]+PD,i0[-1]+1;A=ab[:,lo:hi].copy()
for c in range(1,PD+1): A[c,hi-lo-c:]=0
p=solveh_banded(A,b[lo:hi],lower=True);t=G['t'];gr=np.exp(np.array([t[i+1:i+PD+1].mean() for i in range(lo,hi)]));x=((np.arange(nx)[:,None]+(1+s_)/2)/nx).ravel();l=len(gr)//2;rq=gr[l];e=int(np.argmin(abs(np.exp(kn)-rq)));RTf=RT.astype(float)[min(e,NE-1),0];th=RTf[2]*x+RTf[7]*np.sinh(RTf[12]*x)
print('line r=%.1f: p at pi-theta:'%rq,' '.join('%.3g:%.0e'%(np.pi-th[i],p[l,i]) for i in np.r_[0:200:16,200:M2-200:40,M2-200:M2:8]));wx=np.tile(w_,nx)/(2*nx);A1=np.cumsum(p[l]*wx);print('   integral:',' '.join('%.3g:%.0e'%(np.pi-th[i],A1[i]) for i in np.r_[0:200:16,200:M2-200:40,M2-200:M2:8]))
print('   lines around: largest |p| (all x), and at the last cells:',' '.join('%.0f:%.0e/%.0e'%(gr[k],abs(p[k]).max(),abs(p[k,-64:]).max()) for k in range(l-6,l+7,2)))
