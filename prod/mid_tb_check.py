# mid_tb_check.py: few-second sympy checks for MID_TRUNC_BDRY.md
import sympy as sp, math
x=sp.symbols('x')
for n in range(2,9):
    T=sp.chebyshevt(n,x)
    # expand T_n in C^(2): find support
    cs=[]; rem=sp.expand(T)
    for j in range(n,-1,-1):
        Cj=sp.expand(sp.gegenbauer(j,2,x)); lc=sp.Poly(Cj,x).LC()
        c=sp.Poly(rem,x).coeff_monomial(x**j)/lc if rem!=0 else 0
        if c!=0: cs.append(j); rem=sp.expand(rem-c*Cj)
    d2=sp.expand(sp.diff(T,x,2)/sp.gegenbauer(n-2,2,x))
    print(n,'T->C2 support',cs,' D2 T_n / C2_{n-2} =',sp.simplify(d2),
          " T'(1)=",sp.diff(T,x).subs(x,1)," T'(-1)=",sp.diff(T,x).subs(x,-1))
for R in (25,100):
    a=1-0.25/math.sqrt(R); al=math.acosh(1/a); print('R',R,'a',a,'alpha',al,'1/beta',math.exp(al),'2/L',2/math.log(R))
for rho,N in ((1.2,40),(1.1,40),(1.2,60)): print(rho,N,rho**-(N+1))
