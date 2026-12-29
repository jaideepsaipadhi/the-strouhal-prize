/* 917: int eps'(r)^2 f^2 r dr <= K int eps f'^2 r dr  for f(1) = 0 , eps = the multiplier of 909.   For any q with q_x + q^2/eps + eps_x^2/K <= 0 (x = ln r) and q >= 0 at the end this follows from (eps^(1/2) f_x - q f/eps^(1/2))^2 >= 0.
   q is built step by step: it decreases by h times an upper bound of q^2/eps + eps_x^2/K on the step.  For r > XS eps' = 0 and q = eps/(x - x0) works.   usage: hardy17 K n     (eps as in form.py: E1=.25 DE=4 XS Z0=.06 ZL=1.5) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static const double E1=.25,DE=4,XS=120.22150469537108,Z0=.06,ZL=1.5;
static void ep(double x,double*e,double*ex){double r=exp(x),s=1-r/XS;if(s<0)s=0;double f=E1+(1-s*s)*DE,f1=2*s*DE/XS,u=(r-1)/ZL,g=exp(-u*u);*e=f+g*(Z0-f);*ex=r*(-2*u/ZL*g*(Z0-f)+(1-g)*f1);}
int main(int c,char**v){double K=atof(v[1]);long n=atol(v[2]);double X=log(XS),h=X/n,q=60.,e,d,e2,d2;ep(0,&e,&d);
 for(long i=0;i<n;i++){ep((i+1)*h,&e2,&d2);double lo=(e<e2?e:e2)-60*h,m=(fabs(d)>fabs(d2)?fabs(d):fabs(d2))+200*h;q-=h*(q*q/lo+m*m/K)*(1+1e-12);if(q<=0){printf("K=%g: q reaches 0 at r=%g\n",K,exp((i+1)*h));return 1;}e=e2;d=d2;}
 printf("K=%g , %ld steps: q stays positive, q(XS)=%.4g : inequality holds\n",K,n,q);return 0;}
