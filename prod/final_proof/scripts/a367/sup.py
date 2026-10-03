import sympy as sp
x,y,nu,a,b=sp.symbols('x y nu a b',real=True)
r=sp.sqrt(x**2+y**2); s=r-x
phi=r**(-a)*(1+s)**(-b)
L=sp.diff(phi,x)-nu*(sp.diff(phi,x,2)+sp.diff(phi,y,2))
# write in polar: x=r cos t ; use r,s variables: x=r-s, y^2 = r^2-x^2 = s(2r-s)
R,S=sp.symbols('R S',positive=True)
Q=sp.simplify((L/phi).subs(y,sp.sqrt(S*(2*R-S))).subs(x,R-S))
Q=sp.simplify(Q.subs(R,R))
print(sp.factor(sp.simplify(Q*R**2*(1+S)**2)))
