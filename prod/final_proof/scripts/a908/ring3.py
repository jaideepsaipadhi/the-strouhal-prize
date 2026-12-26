# where does the low-order defect sit?  strong residual (curl form is avoided): tangential and radial momentum residual minus its gradient part is hard; instead test the weak form with lifts that are supported on ONE side only and vanish at 48 to third order
import sys;exec(open('ring.py').read().split("x=(gx+1)/2;w=gw/2;Ri=")[0])
x=(gx+1)/2;w=gw/2
bub=[(x**2*(1-x)**2,2*x*(1-x)**2-2*x**2*(1-x),2-12*x+12*x**2)]
for side,s in (('in',-1.),('out',1.)):
    L=[(a,s*b,c) for a,b,c in bub];F=inner(48-x) if side=='in' else outer(48+x);R=rows(F,48+s*x,w,L)[0]
    print(side,'one-sided bubble rows, max over |m|<=6 by k:',' '.join('%.0e'%abs(R[KO+k][M-6:M+7]).max() for k in range(KO+1)),' (scale of nu om om_chi: %.0e)'%(nu*2*np.pi*48*abs(F[2][KO+1]).max()*2))
