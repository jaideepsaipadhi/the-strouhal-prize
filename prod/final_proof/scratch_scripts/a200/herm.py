import sympy as sp
tau,eta=sp.symbols('tau eta'); f=sp.Function('f')(tau,eta)
L=lambda h: sp.diff(h,eta,2)+eta/2*sp.diff(h,eta)+h/2
D=lambda h: sp.diff(h,tau)-eta/2*sp.diff(h,eta)
S=sp.diff(f,tau)-L(f)
lhs=D(D(f))-2*D(f)+sp.Rational(3,4)*f   # (D-1/2)(D-3/2)
rhs=D(S)-sp.Rational(3,2)*S+sp.diff(S,eta,2)+sp.diff(f,eta,4)
print('identity residual:',sp.simplify(sp.expand(lhs-rhs)))
import math
for cls,ns in [('n>=1',range(1,60)),('even n>=2',range(2,60,2)),('odd n>=1',range(1,60,2))]:
    c2=max(math.sqrt((n+1)*(n+2))/(n/2)/1 /1 for n in ns)/1
    c2=max(math.sqrt((n+1)*(n+2))/2/(n/2) for n in ns)
    c4=max(math.sqrt((n+1)*(n+2)*(n+3)*(n+4))/4/((n/2)**2) for n in ns)
    print(cls,'c2=||d^2 L^-1||',round(c2,4),'c4=||d^4 L^-2||',round(c4,4))
