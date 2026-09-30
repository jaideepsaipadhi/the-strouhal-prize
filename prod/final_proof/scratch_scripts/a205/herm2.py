import sympy as sp
t,e=sp.symbols('tau eta'); f=sp.Function('f')(t,e)
D=lambda g: sp.diff(g,t)-e/2*sp.diff(g,e); L=lambda g: sp.diff(g,e,2)+e/2*sp.diff(g,e)+g/2
S=sp.diff(f,t)-L(f); d2=lambda g: sp.diff(g,e,2)
lhs=D(D(f)-f/2)-sp.Rational(3,2)*(D(f)-f/2)
print('identity 200:', sp.simplify(sp.expand(lhs-(D(S)-sp.Rational(3,2)*S+d2(S)+sp.diff(f,e,4)))))
print('expansion 205:', sp.simplify(sp.expand(D(S)-sp.Rational(3,2)*S-(sp.diff(S,t)-L(S)+d2(S)-S))))
