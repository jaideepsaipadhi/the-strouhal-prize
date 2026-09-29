# mid_tbm_: tiny symbolic checks (seconds). New file; modifies nothing.
import sympy as sp
p,m,n=sp.symbols('phi m n',real=True)
Th=sp.Function('Th')(p); f=sp.Function('f')(p)
D=lambda g: sp.diff(g,p)/Th
lhs=sp.expand(Th**3*D(D(f))); rhs=sp.expand(Th*sp.diff(f,p,2)-sp.diff(Th,p)*sp.diff(f,p))
print("Th^3 Dth^2 f == Th f'' - Th' f':", sp.simplify(lhs-rhs)==0)
print("Th^3 Dth f == Th^2 f':", sp.simplify(sp.expand(Th**3*D(f))-Th**2*sp.diff(f,p))==0)
ms=range(0,200)
print("sup |m|/(1+m^2) =",max(abs(k)/(1+k*k) for k in ms),"; sup m^2/(1+m^2)<1:",max(k*k/(1+k*k) for k in ms)<1)
# additive vs multiplicative weight: (1+n)^2(1+m^2) >= (1+n)^2+m^2 >= n|m|
ok=all((1+a)**2*(1+b*b)>=(1+a)**2+b*b>=a*b for a in range(300) for b in range(300)); print("weight ordering:",ok)
