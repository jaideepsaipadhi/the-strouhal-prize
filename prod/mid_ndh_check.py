# mid_ndh_: tiny symbolic checks (seconds). (1) 2D identity curl[(U.grad)v+(v.grad)U]=(U.grad)w_v+(v.grad)w_U for div-free U,v
# (2) minimal Dirichlet energies of mode-m extensions used in Lemma TR.
import sympy as sp
x,y=sp.symbols('x y'); a,b=sp.Function('a')(x,y),sp.Function('b')(x,y)
U=(sp.diff(a,y),-sp.diff(a,x)); v=(sp.diff(b,y),-sp.diff(b,x))
curl=lambda F: sp.diff(F[1],x)-sp.diff(F[0],y)
adv=lambda A,B: tuple(A[0]*sp.diff(B[i],x)+A[1]*sp.diff(B[i],y) for i in range(2))
lhs=curl(tuple(p+q for p,q in zip(adv(U,v),adv(v,U))))
wv,wU=curl(v),curl(U)
rhs=U[0]*sp.diff(wv,x)+U[1]*sp.diff(wv,y)+v[0]*sp.diff(wU,x)+v[1]*sp.diff(wU,y)
print("identity:",sp.simplify(sp.expand(lhs-rhs))==0)
r=sp.symbols('r',positive=True); R,m,A=sp.Integer(5),sp.Integer(3),sp.Integer(1)
E=lambda u: sp.simplify(2*sp.pi*sp.integrate((sp.diff(u,r)**2+m**2*u**2/r**2)*r,(r,1,R)))
uin=A*(r**m-r**-m)/(R**m-R**-m); print("annulus u(1)=0:",sp.simplify(E(uin)-2*sp.pi*m*A**2*(R**m+R**-m)/(R**m-R**-m)))
uex=A*(R/r)**m; print("exterior:",sp.simplify(2*sp.pi*sp.integrate((sp.diff(uex,r)**2+m**2*uex**2/r**2)*r,(r,R,sp.oo))-2*sp.pi*m*A**2))
u0=A*sp.log(r)/sp.log(R); print("m=0 annulus:",sp.simplify(2*sp.pi*sp.integrate(sp.diff(u0,r)**2*r,(r,1,R))-2*sp.pi*A**2/sp.log(R)))
