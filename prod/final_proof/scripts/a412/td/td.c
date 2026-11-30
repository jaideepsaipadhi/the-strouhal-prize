/* 632: Monte-Carlo check of transit-time domination. Paths: dX=(1-d(X)G(Y/b(X)))dt+sqrt(2nu)dB1, dY=sqrt(2nu)dB2 (V_b neglected).
   Estimate Phi(x)=E[e^{-i k Om T_x}] over first passage time T_x to level x, from x0, Y0~ lateral start; compare wake vs free. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
static unsigned long long s=88172645463325252ULL;
static double U01(){ s^=s<<13; s^=s>>7; s^=s<<17; return (s>>11)*(1.0/9007199254740992.0); }
static double gauss(){ double u=U01(),v=U01(); return sqrt(-2*log(u+1e-300))*cos(2*M_PI*v); }
int main(int argc,char**argv){
  double nu=0.04, Om=2*M_PI/16.398; int k=atoi(argv[1]); double x0=atof(argv[2]), y0=atof(argv[3]); int NP=atoi(argv[4]); double dt=0.05;
  double xs[]={x0+50,x0+200,x0+500,x0+1000,x0+2000}; int nx=5;
  for(int wake=0;wake<2;wake++){
    double complex acc[5]={0}; 
    for(int p=0;p<NP;p++){
      double X=x0,Y=y0,t=0; int j=0;
      while(j<nx){
        double xv=X+20, b=2*sqrt(nu*xv), d=1.4/(sqrt(M_PI)*b), u=1.0-(wake? d*exp(-(Y/b)*(Y/b)):0.0);
        X+=u*dt+sqrt(2*nu*dt)*gauss(); Y+=sqrt(2*nu*dt)*gauss(); t+=dt;
        while(j<nx && X>=xs[j]){ acc[j]+=cexp(-I*k*Om*t); j++; }
      }
    }
    printf("%s:",wake?"wake":"free"); for(int j=0;j<nx;j++) printf("  x=%5.0f |Phi|=%.4e",xs[j],cabs(acc[j])/NP); printf("\n");
  }
}
