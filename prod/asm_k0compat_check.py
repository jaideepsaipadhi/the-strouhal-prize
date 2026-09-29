# asm-k0-compat: symbolic check of the k=0 exterior psi-DtN moment formula (seconds)
import sympy as sp
r,s,R=sp.symbols('r s R',positive=True)
for n in [1,2,3]:
    om=s**-5  # test vorticity mode
    G=lambda r_,s_: sp.Piecewise(((r_/s_)**n-(R**2/(r_*s_))**n,r_<s_),((s_/r_)**n-(R**2/(r_*s_))**n,True))/(2*n)
    # particular psi_n(r) = int_R^inf G(r,s) om(s) s ds, check ODE psi''+psi'/r-n^2psi/r^2 = -om
    p=sp.integrate(((s/r)**n-(R**2/(r*s))**n)/(2*n)*om*s,(s,R,r))+sp.integrate(((r/s)**n-(R**2/(r*s))**n)/(2*n)*om*s,(s,r,sp.oo))
    p=sp.simplify(p)
    ode=sp.simplify(sp.diff(p,r,2)+sp.diff(p,r)/r-n**2*p/r**2+r**-5)
    beta=sp.simplify(sp.diff(p,r).subs(r,R)); pred=sp.simplify(R**(n-1)*sp.integrate(s**(1-n)*om,(s,R,sp.oo)))
    print(n,'ODE resid',ode,'psi(R)',sp.simplify(p.subs(r,R)),'beta-pred',sp.simplify(beta-pred))
import math
R=200.
for n in [2,3]:
    c0=math.log(1+2*math.sqrt(2))
    print('n',n,'X0 bound coef (times e):',math.sqrt(2)*(c0+0.5*math.log(R)+1/(2*(n-1)))/(n-1))
