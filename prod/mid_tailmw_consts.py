# mid-tail-mweight constants (float mpmath, <1 s). New file; reads nothing.
from mpmath import mp, mpf, sqrt, log, e
mp.dps=30
nu=mpf('0.04'); a=1/(2*nu); R=mpf(25); x=a*R; c8=1-1/(8*x)
M=mpf('0.1264'); B=a*sqrt(2*R)*(1+1/R)*M/c8
def sig(m):  # Segura: q_m - 1 < sig
    p=m+mpf(1)/2; return (p+sqrt(p*p+x*x))/x-1
def w(m): return (1+1/R)*x*sig(m)/c8 + B*(1+sig(m))
def wlin(m): p=m+mpf(1)/2; return (1+1/R)*x*(p/x+p*p/(2*x*x))/c8+B*(1+p/x+p*p/(2*x*x))
print('B',B,'w0',w(0),'w24',w(24),'wHGtable24',wlin(24))
fail=[m for m in range(0,200) if w(m)>12.2+1.08*m]; print('12.2+1.08m fails first at m=',fail[:3])
N=200000
r1=max(w(m)/(1+m) for m in range(25,N)); print('C_lin sup_{m>=25} w/(1+m) ~',r1,'limit',((1+1/R)*2/c8+2*B/x))
s2=2*sum(w(m)**2/mpf(m)**4 for m in range(25,20000)); tail=2*(2.2)**2/mpf(19999)  # crude tail majorant
print('C_h2 sqrt(sum_{|m|>=25} w^2/m^4) <=',sqrt(s2+tail))
rmu=[w(m)*R/sqrt(m*m+x*x) for m in (25,100,1000,10000,10**6)]; print('C_mu ratios',rmu,'limit',R*((1+1/R)*2/c8+2*B/x))
for rho in (mpf('1.01'),mpf('1.05'),mpf('1.1')):
    print('rho',rho,'sup w rho^-m',max(w(m)*rho**(-m) for m in range(25,5000)))
