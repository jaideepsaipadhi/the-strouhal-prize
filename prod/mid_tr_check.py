# mid_tr_: tiny symbolic/number checks for MID_TRUNCATION.md (seconds)
import sympy as sp, math
xi,ph=sp.symbols('xi phi',real=True); f=sp.Function('f')(xi,ph); g=sp.Function('g')(xi,ph)
a=sp.Function('a')(xi); a1=sp.diff(a,xi)/(-1)*0+sp.Function('a1')(xi)
Th=1-a*sp.cos(ph); c=a1*sp.sin(ph)/Th
Dth=lambda u: sp.diff(u,ph)/Th; Dxt=lambda u: sp.diff(u,xi)+c*sp.diff(u,ph)
L2=Dxt(Dxt(f))+Dth(Dth(f)); NL=Dth(g)*Dxt(f)-Dxt(g)*Dth(f)
for name,e in [('Th^3*Lap',Th**3*L2),('Th^2*J',Th**2*NL)]:
    e=sp.expand(sp.simplify(e))
    den=sp.denom(sp.together(e)); print(name,'denominator:',sp.simplify(den))
    num=sp.together(e)
    # max trig degree in phi of coefficients
    ee=sp.expand(sp.fu(sp.together(e)))
    print('  polynomial in cos/sin:', not sp.together(e).has(1/Th))
# exact Fourier decay of 1/Th: beta=(1-sqrt(1-a^2))/a ; alpha_max=acosh(1/a)
for r in [1,5,25,50,100]:
    d=0.25*r**-0.5; A=1-d; b=(1-math.sqrt(1-A*A))/A
    m10=math.log(1e-10*math.sqrt(1-A*A)/2)/math.log(b)
    print(f"r={r:4d} a={A:.4f} beta={b:.4f} alpha={math.acosh(1/A):.4f} amp={1/math.sqrt(1-A*A):.2f} m(1e-10)={m10:.0f}")
# Chebyshev tail of e^{L(1-x)} : |a_n|=2 e^L I_n(L) <= 2 e^L (L/2)^n e^{L^2/4}/n!
L=math.log(100)
for n in [20,25,30,35,40]:
    print(n, 2*math.exp(L)*(L/2)**n*math.exp(L*L/4)/math.factorial(n))
