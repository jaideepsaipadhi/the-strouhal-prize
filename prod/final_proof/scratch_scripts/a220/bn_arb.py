# arb enclosure of |b_n(R0,0)| (odd n): |b_n| = (c0/2pi) 2^{n/2} n!^{-1/2} [ ∫_0^S f_n ds + tail ],  f_n = (sqrt(nu) x)^{-1}(R0/x)^m J_n(s/sqrt(nu x))
# J_n(a)=∫_0^∞ u^n e^{-au-u^2} du ; J_0 = (sqrt(pi)/2) e^{a^2/4} erfc(a/2), J_1 = 1/2 - a J_0/2, J_{k+1} = (k J_{k-1} - a J_k)/2 (exact)
# tail s>S: J_n(a)<=n!/a^{n+1} => ∫_S^∞ f_n <= n! nu^{n/2} R0^m/(n S^n)  (x^{(n+1)/2-1-m}=1)
import sys
from flint import arb, acb, ctx
ctx.prec=int(sys.argv[3]) if len(sys.argv)>3 else 256
nu=arb(2)/65; R0=arb(200); c0=arb(2)**arb('0.25')*(2*arb.pi())**arb('0.25'); snu=nu.sqrt()
def J(n,a):
    j0=acb(arb.pi()).sqrt()/2*(a*a/4).exp()*(a/2).erfc()
    if n==0: return j0
    jm,jc=j0,acb(1)/2-a*j0/2
    for k in range(1,n): jm,jc=jc,(k*jm-a*jc)/2
    return jc
def bn(n,S=None):
    m=arb(n-1)/2
    S=arb(2000)
    def f(s,an):
        x=s+R0
        sq=(nu*x).sqrt(analytic=an); lg=(acb(R0)/x).log(analytic=an)
        if not (sq.is_finite() and lg.is_finite()): return acb('nan')
        return (m*lg).exp()*J(n,s/sq)/(snu*x)
    pts=[0,1,10,100,2000]
    I=acb(0)
    for a_,b_ in zip(pts[:-1],pts[1:]): I+=acb.integral(f,a_,b_,rel_tol=arb(2)**-40)
    tail = arb(n).fac()*nu**(arb(n)/2)*R0**m/(n*S**n)   # J_n(a)<=n!/a^{n+1}
    pre=c0/(2*arb.pi())*arb(2)**(arb(n)/2)/arb(n).fac().sqrt()
    return pre*I.real, pre*tail
if __name__=='__main__':
    import time
    n0,n1=int(sys.argv[1]),int(sys.argv[2])
    for n in range(n0,n1+1,2):
        t=time.time(); v,tl=bn(n); up=v.upper()+tl.upper(); lo=v.lower()
        print(n, lo.str(12,radius=False), up.str(12,radius=False), '%.1fs'%(time.time()-t), flush=True)
