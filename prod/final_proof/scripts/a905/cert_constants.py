"""905: interval (Arb) enclosures of the analytic constants used in 897, 901, 902, 905.  Prints lower/upper ends; every assert is on certified balls.
Inputs that are NOT certified here and appear as parameters: M = sup|u| of the coefficient, Omega (an interval), the weak norms of the Oseen kernels."""
from flint import arb,acb,ctx
ctx.prec=200;pi=arb.pi();q=lambda s:arb(s)
def show(n,x): print('%-58s [%s, %s]'%(n,x.lower().str(12,radius=False),x.upper().str(12,radius=False)))
nu=arb(1)/25;Om=arb('0.38316 +/- 0.00002')
# 1. C of 897
C=1/(2*pi).sqrt();show('C = (2 pi)^{-1/2}',C)
# 2. Lemma S0: kappa=(2 pi int_0^inf (K0(r)/2pi)^{6/5} r dr)^{5/6}
p=arb(6)/5;eps=arb(1)/2**20;Rm=arb(20)
# K0 is positive and decreasing: on [a,b]  K0(b)^p (b^2-a^2)/2 <= int K0^p r dr <= K0(a)^p (b^2-a^2)/2
def K0r(a): return arb(a).bessel_k(0)
n=6000;L=(Rm/eps).log();lo_=arb(0);up=arb(0);a=eps;fa=(K0r(a)/(2*pi))**p
for i in range(1,n+1):
    b=(eps*(L*i/n).exp()) if i<n else Rm;fb=(K0r(b)/(2*pi))**p;w=(b*b-a*a)/2;lo_+=fb*w;up+=fa*w;a,fa=b,fb
mid=lo_.union(up)
# 0<r<eps: 0<K0(r)<=(ln(2/r)+1)(1+r^2)  <= 2 ln(2/r) (r<2^-20); r ln(2/r)^{6/5} is increasing there
low=(2*(2/eps).log()/(2*pi))**p*eps**2
# r>20: K0(r)<=sqrt(pi/(2r))e^{-r} <= e^{-r};  int r e^{-6r/5}/(2pi)^{6/5} <= e^{-24}(20/1.2+1/1.44)
hi=(-Rm*p).exp()*(Rm/p+1/p**2)
I=mid+arb(0).union(low)+arb(0).union(hi);kap=(2*pi*I)**(arb(5)/6);c=kap**(arb(3)/4)*(1/(2*pi.sqrt()))**(arb(1)/4)*(arb(3)**(arb(1)/4)+arb(3)**(-arb(3)/4))
show('kappa (S0)',kap);show('S0: |v|_inf <= c |v|_6^{3/4}|lap v|_2^{1/4}, c',c)
# 3. Lemmas E and E' for k=1..4
for Ms in ('1.00','1.05'):
    M=arb(Ms)
    for k in (1,2,3,4):
        s=(M/nu.sqrt()+(M*M/nu+4*k*Om).sqrt())/(2*k*Om);g=s/nu.sqrt();h=(1+nu*(1/nu)+M*g)/(k*Om)
        print('M=%s k=%d: E |v|<=%s|f|, |grad v|<=%s|f| ; E'' |om|<=%s|F|, |v|<=%s|F|'%(Ms,k,(s*s).upper().str(6,radius=False),g.upper().str(6,radius=False),g.upper().str(6,radius=False),h.upper().str(6,radius=False)))
# 4. Lieb-Loss weak-Young constants (902 tail)
def hls(mu,pp,r): return 1/(1-mu)/(pp*r)*((mu/(1-1/pp))**mu+(mu/(1-1/r))**mu)
F=lambda a,b:arb(a)/b
for n,x in (('weak Young v2 (1/2;6/5,3/2)',hls(F(1,2),F(6,5),F(3,2))),('weak Young grad (2/3;6/5,2)',hls(F(2,3),F(6,5),arb(2))),('weak Young v (1/3;6/5,6/5)',hls(F(1,3),F(6,5),F(6,5)))): show(n,x)
# 5. product constant 902: be*(c*3^{-3/4}*1+ 1/4*1) <= C and c*3^{-3/4} <= C ; osc x osc in L^{6/5}: be*(2 pi)^{-1/6}
be=F(27,50);x=c*arb(3)**(-F(3,4));y=be*(x+F(1,4));zz=be*C**F(1,3)
show('sup bound of the mean part, c 3^{-3/4}',x);show('mean x mean in L^{6/5}, 0.54(..)',y);show('wave x wave in L^{6/5}, 0.54 C^{1/3}',zz)
assert bool(x<C) and bool(y<C);print('mean parts: constant <= C CERTIFIED');assert bool(zz<C);print('wave x wave: constant <= C CERTIFIED')
