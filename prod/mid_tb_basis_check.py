# mid_tb_basis_check.py: few-second sympy checks for MID_TB_BASIS.md
import sympy as sp
xi,ph,nu=sp.symbols('xi phi nu',real=True)
a=sp.Function('a')(xi); Th=1-a*sp.cos(ph); c=sp.diff(a,xi)*sp.sin(ph)/Th
Dx=lambda f: sp.diff(f,xi)+c*sp.diff(f,ph); Dt=lambda f: sp.diff(f,ph)/Th
f=sp.Function('f')(xi,ph); ps=sp.Function('psi')(xi,ph); om=sp.Function('om')(xi,ph)
print('[Dxi,Dth]=0:',sp.simplify(Dx(Dt(f))-Dt(Dx(f)))==0)
print('Jacobian div form:',sp.simplify(Dx(om*Dt(ps))-Dt(om*Dx(ps))-(Dt(ps)*Dx(om)-Dx(ps)*Dt(om)))==0)
Hx=nu*Dx(om)-om*Dt(ps); Ht=nu*Dt(om)+om*Dx(ps)
lhs=Dx(Hx)+Dt(Ht); rhs=nu*(Dx(Dx(om))+Dt(Dt(om)))-(Dt(ps)*Dx(om)-Dx(ps)*Dt(om))
print('r^2 F0 = Dxi Hxi + Dth Hth:',sp.simplify(lhs-rhs)==0)
print('(xi,phi) chart form:',sp.simplify(lhs-(sp.diff(Th*Hx,xi)+sp.diff(sp.diff(a,xi)*sp.sin(ph)*Hx+Ht,ph))/Th)==0)
x=sp.symbols('x')
print('C2_n(1)=binom(n+3,3):',[sp.gegenbauer(n,2,1)==sp.binomial(n+3,3) for n in range(8)])
