"""923: the numbers K(d,n) = sup { max |p| on [-1,1] : deg p <= d , |p| <= 1 at the n Gauss nodes g_i } , with proof.
 Let y_j = cos(pi j/N).  For every j a vector w (from a linear programme, in floating point) with  sum_i w_i P_k(g_i) = P_k(y_j) + rho_k , k <= d , is corrected by  - lam_i sum_k (2k+1)/2 rho_k P_k(g_i)  (lam_i: Gauss weights, discrete orthogonality),
 so that the formula  p(y_j) = sum w'_i p(g_i)  is exact for deg p <= d.  Hence |p(y_j)| <= sum |w_i| + sum_k (2k+1) |rho_k| , and by Ehlich and Zeller  max |p| <= max_j |p(y_j)| / cos(pi d/(2N)) .  All of this is evaluated in ball arithmetic.
 The programs use 1.01 times the largest value of the linear programme at some points x (functions supconst in ../a909/flowerr.py and cell3.py).      usage: nodes.py"""
import sys,os,time
import numpy as np
from numpy.polynomial.legendre import leggauss,legvander
from scipy.optimize import linprog
from flint import arb,ctx
ctx.prec=128;t0=time.time();bad=0
def used(n,d,xs):
    g=leggauss(n)[0];A=legvander(g,d);return 1.01*max(linprog(np.ones(2*n),A_eq=np.c_[A.T,-A.T],b_eq=legvander(np.array([x]),d)[0],bounds=(0,None),method='highs').fun for x in xs)
def leg(x,d):
    o=[arb(1),x]
    for k in range(1,d): o.append(((2*k+1)*x*o[k]-k*o[k-1])/(k+1))
    return o[:d+1]
for n,xs in ((10,np.r_[1.,np.linspace(.8,1,21)[:-1]]),(14,np.r_[1.,np.linspace(.8,1,21)[:-1]]),(24,np.r_[1.,np.linspace(.9,1,11)[:-1]])):
    g=np.sort(leggauss(n)[0]);G=[arb.legendre_p_root(n,i) for i in range(n)];G=G[::-1];assert all(abs(float(a.mid())-b)<1e-14 for a,b in zip(G,g));PG=[leg(x,n-1) for x in G];out=[]
    for d in range(0,n):
        u=used(n,d,xs);N=max(24*d,4);best=0.;A=legvander(g,d)
        for j in range(N//2+1):                                                             # symmetric in x
            y=(arb.pi()*j/N).cos();r=linprog(np.ones(2*n),A_eq=np.c_[A.T,-A.T],b_eq=legvander(np.array([float(y.mid())]),d)[0],bounds=(0,None),method='highs');w=r.x[:n]-r.x[n:];Py=leg(y,d);W=[arb(float(v)) for v in w];s=sum(abs(v) for v in W)
            for k in range(d+1): s+=(2*k+1)*abs(sum(W[i]*PG[i][k] for i in range(n))-Py[k])
            best=max(best,float(s.upper()))
        K=float((arb(best)/(arb.pi()*d/(2*N)).cos()).upper());ok=K<=u;bad+=not ok;out.append('%d: %.4f <= %.4f%s'%(d,K,u,'' if ok else ' FAILS'))
    print('n = %d nodes ; degree: proved bound <= number used\n   '%n+' ; '.join(out),flush=True)
# Lebesgue constants of the Gauss nodes.  Beyond the last node the Lebesgue function is a polynomial with all its zeros between the nodes, so it increases there ; between the nodes it is evaluated on 4000 small balls.  So its maximum is the value at x = 1.
ctx.prec=80
for n in range(2,25):
    G=[arb.legendre_p_root(n,i) for i in range(n)];W=[]
    for i in range(n):
        p=arb(1)
        for k in range(n):
            if k!=i: p*=G[i]-G[k]
        W.append(1/p)
    def lam(x):
        o=arb(0)
        for i in range(n):
            p=W[i]
            for k in range(n):
                if k!=i: p*=x-G[k]
            o+=abs(p)
        return o
    top=lam(arb(1));g=float(max(G[0].upper(),G[-1].upper()));M=4000;inn=max(float(lam(arb(g*(k+.5)/M,g*.5001/M)).upper()) for k in range(M));ok=inn<float(top.lower());bad+=not ok
    if n in (8,10,12,14,18,22,24): print('n = %d: Lebesgue constant %.6f (at x = 1) ; between the nodes at most %.4f %s'%(n,float(top.mid()),inn,'' if ok else 'FAILS'),flush=True)
print('ALL TRUE' if not bad else '%d FAIL'%bad,'(%.0fs)'%(time.time()-t0))
