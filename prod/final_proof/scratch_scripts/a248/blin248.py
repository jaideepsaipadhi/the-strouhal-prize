# 248: B_lin in arb at eta_b = 4.855 and 4.85 with C_mv(L = eta_b) (plateau covers eta_b); margin at (R0, eta_b) (236: min there)
from flint import arb, ctx
from cmv248 import cmv
ctx.prec=120
nu=arb(2)/65; R0=arb(200); be=arb(13); D=arb('1.3635'); pi=arb.pi(); A=D/(4*pi*nu).sqrt(); T=be*A*nu.sqrt()
def m0(e):
    s=nu*e*e/R0; q=(1+s).sqrt(); d=nu*e*e/(q+1); return be*(d*(1-2*nu*be)+nu)/q-1-T*e*(-e*e/4).exp()
def Mf(m): return ((1-(-2*m).exp())/(2*m)).sqrt()/(1-(-m).exp())
for eb in ['4.85','4.855','5.0','5.58']:
    e=arb(eb); C,_=cmv(eb); m=m0(e); B=(arb('0.2')*e*e).exp()*C*Mf(m)
    B8=(arb('0.2')*e*e).exp()*arb('8.465')*Mf(m)
    print('eta_b',eb,'m',m.str(6),'Mf',Mf(m).str(6),'C_mv',C.str(6),'B_lin',B.str(6),'lnB',B.log().str(6),'| with 8.465:',B8.str(6))
