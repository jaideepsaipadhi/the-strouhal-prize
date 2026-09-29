# asm_k0dtn_: C_theta(R)=int_E W^{-2} r^{-1} dA, W^2=(1+r)(1+r(1-cos th)); layer term pi-ish bound (seconds)
from mpmath import mp, quad, cos, pi, inf, atan, sqrt
mp.dps=15
def inner(r): # int_{-pi}^{pi} dth/(1+r(1-cos th)) exact = 2pi/sqrt(1+2r)
    return 2*pi/sqrt(1+2*r)
for R in (50,100,200):
    Ct=quad(lambda r: inner(r)/(1+r),[R,inf])   # r dr * r^{-1} * 1/(1+r)
    lay=2*pi*quad(lambda r: 1/((1+r)*(1+2*r)),[R,inf])
    print(R,'C_theta=',float(Ct),' layer<=',float(lay),' total/pi=',float((Ct+lay)/pi))
