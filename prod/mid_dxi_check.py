# mid-dxi-tail tiny check (seconds): column norms of multiplication by T_k in C^(2) basis,
# Y weight v_j = rho^j (j+3)/2 ; exact rationals via sympy linearization.
import sympy as sp
x=sp.symbols('x')
def c2coef(p,deg):
    # express polynomial p in C^(2) basis
    p=sp.Poly(sp.expand(p),x); out=[0]*(deg+1)
    for j in range(deg,-1,-1):
        cj=sp.Poly(sp.gegenbauer(j,2,x),x)
        a=p.coeff_monomial(x**j)/cj.coeff_monomial(x**j) if p.degree()>=j else 0
        out[j]=a; p=p-sp.Poly(a*cj.as_expr(),x) if a!=0 else p
    return out
for rho in [1, sp.Rational(11,10)]:
  for k in [1,2,3,5]:
    worst=0
    for n in [0,1,2,5,10,20]:
        co=c2coef(sp.chebyshevt(k,x)*sp.gegenbauer(n,2,x),n+k)
        s=sum(abs(c)*rho**j*sp.Rational(j+3,2) for j,c in enumerate(co))/(rho**n*sp.Rational(n+3,2))
        worst=max(worst,float(s)); 
    print('rho',float(rho),'k',k,'max col norm',worst,'rho^k',float(rho**k))
