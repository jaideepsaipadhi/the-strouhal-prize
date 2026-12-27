/* products of the linearised equation for many fields at once.   gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC -o /tmp/w913/c/lin.so lin.c
   U (3 components u_r, u_theta, omega ; harmonics 0..KU ; p points), X (n fields, same layout, harmonics 0..KC), real and imaginary parts in separate arrays.
   for every field i and test harmonic k = ks[a]:  F = sum_l -( w_U(l) x_t(k-l) + w_x(k-l) U_t(l) ) + ik ( Om x_r(k) + d_i U_r(k) ) ,   T = sum_l ( w_U(l) x_r(k-l) + w_x(k-l) U_r(l) ) + ik ( Om x_t(k) + d_i U_t(k) )
   nz[i*(KC+1)+h] = 0: harmonic h of field i vanishes */
#include <stdlib.h>
#include <string.h>
#include <omp.h>
void lin(long n,long p,long nk,const long*ks,long KU,long KC,const double*Ur,const double*Ui,const double*Xr,const double*Xi,const long*nz,double Om,const double*d,double*Fr,double*Fi,double*Tr,double*Ti){
  #pragma omp parallel for collapse(2) schedule(dynamic)
  for(long i=0;i<n;i++) for(long a=0;a<nk;a++){
    long k=ks[a];double*fr=Fr+(i*nk+a)*p,*fi=Fi+(i*nk+a)*p,*tr=Tr+(i*nk+a)*p,*ti=Ti+(i*nk+a)*p;memset(fr,0,p*8);memset(fi,0,p*8);memset(tr,0,p*8);memset(ti,0,p*8);
    const double*xr=Xr+i*3*(KC+1)*p,*xi=Xi+i*3*(KC+1)*p;
    for(long l=-KU;l<=KU;l++){ long h=k-l,la=labs(l),ha=labs(h);if(ha>KC||!nz[i*(KC+1)+ha])continue;double sl=l<0?-1.:1.,sh=h<0?-1.:1.;
      const double*u0=Ur+la*p,*v0=Ui+la*p,*u1=Ur+(KU+1+la)*p,*v1=Ui+(KU+1+la)*p,*u2=Ur+(2*(KU+1)+la)*p,*v2=Ui+(2*(KU+1)+la)*p;
      const double*x0=xr+ha*p,*y0=xi+ha*p,*x1=xr+(KC+1+ha)*p,*y1=xi+(KC+1+ha)*p,*x2=xr+(2*(KC+1)+ha)*p,*y2=xi+(2*(KC+1)+ha)*p;double s2=sl*sh;
      #pragma omp simd
      for(long j=0;j<p;j++){
        fr[j]-=u2[j]*x1[j]-s2*v2[j]*y1[j]+x2[j]*u1[j]-s2*y2[j]*v1[j];
        fi[j]-=sh*u2[j]*y1[j]+sl*v2[j]*x1[j]+sl*x2[j]*v1[j]+sh*y2[j]*u1[j];
        tr[j]+=u2[j]*x0[j]-s2*v2[j]*y0[j]+x2[j]*u0[j]-s2*y2[j]*v0[j];
        ti[j]+=sh*u2[j]*y0[j]+sl*v2[j]*x0[j]+sl*x2[j]*v0[j]+sh*y2[j]*u0[j];}
    }
    if(k>0){ double c=k*Om,e=k*d[i];
      if(k<=KC&&nz[i*(KC+1)+k]){ const double*x0=xr+k*p,*y0=xi+k*p,*x1=xr+(KC+1+k)*p,*y1=xi+(KC+1+k)*p;
        #pragma omp simd
        for(long j=0;j<p;j++){fr[j]-=c*y0[j];fi[j]+=c*x0[j];tr[j]-=c*y1[j];ti[j]+=c*x1[j];}}
      if(k<=KU&&e!=0){ const double*u0=Ur+k*p,*v0=Ui+k*p,*u1=Ur+(KU+1+k)*p,*v1=Ui+(KU+1+k)*p;
        #pragma omp simd
        for(long j=0;j<p;j++){fr[j]-=e*v0[j];fi[j]+=e*u0[j];tr[j]-=e*v1[j];ti[j]+=e*u1[j];}}}
  }
}
