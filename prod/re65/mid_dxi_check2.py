# mid-dxi-tail: sympy check (seconds) of T->C^(2) conversions used in MID_DXI_TAIL.md
import sympy as sp
x=sp.symbols('x'); C=lambda j: sp.gegenbauer(j,2,x) if j>=0 else 0
ok=True
for n in range(4,12):
    T=sp.chebyshevt(n,x)
    ok&= sp.expand(sp.diff(T,x,2)-2*n*C(n-2))==0
    ok&= sp.expand(sp.diff(T,x)-(C(n-1)-C(n-3)))==0
    ok&= sp.expand(T-sp.Rational(1,2)*((C(n)-C(n-2))/(n+1)-(C(n-2)-C(n-4))/(n-1)))==0
    ok&= sp.expand(x*C(n)-((n+1)*C(n+1)+(n+3)*C(n-1))/(2*(n+2)))==0
print('identities hold:',ok)
