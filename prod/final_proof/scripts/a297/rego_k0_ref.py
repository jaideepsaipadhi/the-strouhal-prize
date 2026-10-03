# referee 297: L2 (not sup) route for loc k=0. |xi|^2/|m|^2 with m=i xi1+nu|xi|^2:
# |xi|>=1: <=1/nu^2 ; |xi|<1: |f^|<=||f||_L1<=|O|^1/2||f||, angular int dtheta/(cos^2+nu^2 rho^2)=2pi/(nu rho sqrt(1+nu^2rho^2))
# => C^2 <= 1/nu^2 + |O|(2pi)^-2 * 2pi*asinh(nu)/nu^2
from flint import arb, ctx
ctx.prec=80; nu=arb(2)/65; pi=arb.pi(); O=pi*(arb(50)**2-arb(20)**2); M0=arb(2490); th=nu*arb('0.4')*M0
C=(1/nu**2 + O/(2*pi)*nu.asinh()/nu**2).sqrt()
print('C_H1(0) <=',C.str(6),' M =',(th*C/arb('0.4')).str(6),' =',(th*C/arb('0.4')/M0).str(5),'M0')
