# mid-cylcorr-cap: capped Lemma B constants (closed form + 1-D quadrature, <2 s)
from mpmath import mp, mpf, sqrt, pi, exp, cos, tanh, quad, acos, findroot, besselk
mp.dps=30; nu=mpf('0.04'); a=1/(2*nu); l=mpf(2); h=mpf(1)
def run(R, cap):
    R=mpf(R); kap=1-1/(2*a*R)-(2/pi)*sqrt(pi/(2*a*l))*exp(-a*l)
    K0=(4*pi*nu)**-0.5/kap
    D=lambda p: R*(1-cos(p-l/R)) if p>l/R else mpf(0)
    s=(lambda t: min(t,h)) if cap=='c' else (lambda t: h*tanh(t/h))
    g=lambda p: R*(1+s(D(p)))**-0.5
    b=acos(1-h/R)+l/R
    Q=2*(quad(g,[0,l/R,b,pi]))
    t=findroot(lambda t: t**2-(K0*Q)**2*(t+R**2), (K0*Q)**2)
    CB=sqrt((1+R+t)/(1+R)); fl=K0*Q/sqrt(1+R)
    return kap,K0,Q,t,CB,fl
for R in [25,50,100,200]:
    for c in 'ch':
        k,K0,Q,t,CB,fl=run(R,c)
        print(R,c,'kap=%.4f K0=%.4f Qhat=%.2f t*=%.4g CBhat=%.2f floor=%.2f'%(k,K0,Q,t,CB,fl))
# Lemma H: C_H = sqrt(1+R)/(1-1/(8aR)); lower bound sqrt(1+R) (axis point, d=0 so What=W)
for R in [25,200]: print('CH',R, sqrt(1+R)/(1-1/(8*a*R)), sqrt(1+R))
print('--- analytic Q upper bounds (no quadrature) ---')
for R in [25,50,100,200]:
    R=mpf(R); kap=1-1/(2*a*R)-(2/pi)*sqrt(pi/(2*a*l))*exp(-a*l); K0=(4*pi*nu)**-0.5/kap
    be=acos(1-h/R); rest=2*pi*R-2*l-2*R*be
    for nm,fac in [('c',1/sqrt(1+h)),('h',1/sqrt(1+h*tanh(1)))]:
        Q=2*l+2*R*be+rest*fac
        t=findroot(lambda t: t**2-(K0*Q)**2*(t+R**2),(K0*Q)**2)
        print(int(R),nm,'Qbar=%.2f CBbar=%.2f'%(Q,sqrt((1+R+t)/(1+R))))
