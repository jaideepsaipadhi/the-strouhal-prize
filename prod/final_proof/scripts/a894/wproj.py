"""best-approximation error of the FULL-gal solution cannot be read off the reduced orbit; proxy: how much of the old/new wake profiles at r is lost by W(n,s)?  Uses vorticity of the orbit shifted: profile at r0 rescaled to r1 by wake similarity (theta ~ width/r) """
from common import *
b=np.load(OUT+'/orbit_K20.npz')['c'];C=gc._core_for(SPEC%1);K=20;M=208;ms=np.arange(-M,M+1)
for r in (24.9,30.9,36.9,42.9,46.9):
    E=[np.asarray(C.basis.eval(np.array([r]),d))[0] for d in range(3)]
    out=[]
    for k in (0,1,2,3): 
        p=[b[K+k]@E[d] for d in range(3)];z=p[2]+p[1]/r-ms**2*p[0]/r**2;a=abs(z);out.append(' '.join('%.0e'%a[M+m] for m in (1,20,60,100,140,176,200,208)))
    print('r=%.1f vort coef at |m|=1,20,60,100,140,176,200,208:'%r,' | '.join(out))
