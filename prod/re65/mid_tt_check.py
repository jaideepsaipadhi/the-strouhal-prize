# mid_tt_check.py: closed-form evaluation of the mid-tt transfer bounds (no orbit data, <1 s)
from math import *
for R,N,M in [(100,40,30),(100,64,40),(25,32,24)]:
    L=log(R)
    smax=2*pi*2.5*R**2/(1+R)**1.5          # sup_r int dphi sigma*What^-3 (r^{1/2}-type increasing)
    Sn=sum(1/sqrt((n+1)*(n+3)) for n in range(N+1))
    EP1=sqrt(3)/(2*pi)*smax*Sn*(2*M+1)
    W2=sqrt(2*pi*(log((1+R)/2)+1/(1+R)-0.5))  # ||What^-2||_{L2(D_R)}
    Wm3=sqrt(2*pi*(3/8-1/(1+R)+0.5/(1+R)**2))  # ||What^-3||_{L2(D_R)}, exact for Ŵ²=1+r
    # cleared-L2 cost: ||sigma What^-3||_{L2}, E[Th^6]<=14.44
    I=sum((1+(R-1)*(i+.5)/4000)**5/(2+(R-1)*(i+.5)/4000)**3 for i in range(4000))*(R-1)/4000
    print(R,N,M,"smax=%.1f Sn=%.3f E_P1=%.3g ||W^-2||=%.3f ||W^-3||=%.4f ||sigW^-3||~%.3g"%(smax,Sn,EP1,W2,Wm3,sqrt(2*pi*14.44*I)))
