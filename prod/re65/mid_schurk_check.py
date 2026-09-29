# mid_schurk: few-second checks (sympy identity + closed-form threshold evals). No orbit data used.
import sympy as sp, math
U1,U2,v1,v2=sp.symbols('U1 U2 v1 v2',real=True)
U=sp.Matrix([U1,U2]); v=sp.Matrix([v1,v2])
M=U*v.T+v*U.T-(U.dot(v))*sp.eye(2)
print("traceless |M|_F^2 - 2|U|^2|v|^2 =",sp.simplify(sum(x**2 for x in M)-2*U.dot(U)*v.dot(v)), " trace M =",sp.simplify(M.trace()))
nu,Om,Gs=0.04,0.3825,2.83
c=lambda k: math.sqrt(k*k*Om*Om+(nu+Gs)**2)/(nu*k*Om)   # Lemma G (mid_glue), INDICATIVE inputs
print("c_k:",[round(c(k),1) for k in range(1,6)])
print("H1 threshold 1/(2 c_1) =",1/(2*c(1)))
# indicative exterior-only R*: h_1(R) ~ A R lnR exp(-(R-R0)/L), A=0.3 at R0=20, L=171 (all INDICATIVE)
A,R0,L=0.3,20.,171.
for R in [25,100,500,1000,1500,2000,2500,3000]:
    h=A*R*math.log(R)*math.exp(-(R-R0)/L); print(R, "h1(R)~%.3g"%h, "2c1h1~%.3g"%(2*c(1)*2*h))
