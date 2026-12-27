/* assembly for orb9.py.   gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC -o /tmp/w912/c/scat2.so scat.c
   scat: S (W x W) += element matrices E (nc x m x m) at the positions ix (nc x m), entries with ix < 0 are skipped
   elem: the same for the linearised Navier-Stokes operator, element matrices computed on the fly.  Cells c, points p, spatial shape functions j (velocity ur, ut, vorticity om; wr, wt, wo = the same times the weights), time functions a, b.
     int [ d_t u - W u_t - U_t om ] v_r + [ d_t u + W u_r + U_r om ] v_t + nu om om_v ;  Wm, Ur, Ut = time matrices (symmetric in a, b) of the coefficients, DT = matrix of d_t                                    */
#include <stdlib.h>
#include <string.h>
void scat(double *S,long W,const double *E,const long *ix,long nc,long m){
  for(long c=0;c<nc;c++){const long *I=ix+c*m;for(long a=0;a<m;a++){if(I[a]<0)continue;double *s=S+I[a]*W;const double *e=E+(c*m+a)*m;for(long b=0;b<m;b++)if(I[b]>=0)s[I[b]]+=e[b];}}
}
static void mtm(double *restrict M,const double *restrict A,const double *restrict G,long np,long q){      /* M += A^T G, A, G: np x q */
  for(long p=0;p+3<np;p+=4){const double *a0=A+p*q,*a1=a0+q,*a2=a1+q,*a3=a2+q,*g0=G+p*q,*g1=g0+q,*g2=g1+q,*g3=g2+q;
    for(long i=0;i<q;i++){double x0=a0[i],x1=a1[i],x2=a2[i],x3=a3[i];double *restrict m=M+i*q;for(long j=0;j<q;j++)m[j]+=x0*g0[j]+x1*g1[j]+x2*g2[j]+x3*g3[j];}}
}
void elem(double *S,long W,long nc,long np,long q,long H,const long *ix,const double *wr,const double *wt,const double *wo,const double *ur,const double *ut,const double *om,const double *Wm,const double *Ur,const double *Ut,const double *DT,double nu){
  double *mass=calloc(nc*q*q,8),*vis=calloc(nc*q*q,8);
  #pragma omp parallel for schedule(static)
  for(long c=0;c<nc;c++){long o=c*np*q;mtm(mass+c*q*q,wr+o,ur+o,np,q);mtm(mass+c*q*q,wt+o,ut+o,np,q);mtm(vis+c*q*q,wo+o,om+o,np,q);}
  #pragma omp parallel
  {double *G=malloc(np*q*8),*M=malloc(q*q*8);
   #pragma omp for schedule(dynamic) collapse(1)
   for(long ab=0;ab<H*H;ab++){long a=ab/H,b=ab%H;if(b<a)continue;
     for(long c=0;c<nc;c++){long o=c*np*q;const double *R=ur+o,*T=ut+o,*O=om+o;memset(M,0,q*q*8);
       for(long p=0;p<np;p++){double w=-Wm[(c*np+p)*H*H+ab],u=-Ut[(c*np+p)*H*H+ab];double *restrict g=G+p*q;const double *restrict t=T+p*q,*restrict z=O+p*q;for(long j=0;j<q;j++)g[j]=w*t[j]+u*z[j];}
       mtm(M,wr+o,G,np,q);
       for(long p=0;p<np;p++){double w=Wm[(c*np+p)*H*H+ab],u=Ur[(c*np+p)*H*H+ab];double *restrict g=G+p*q;const double *restrict r=R+p*q,*restrict z=O+p*q;for(long j=0;j<q;j++)g[j]=w*r[j]+u*z[j];}
       mtm(M,wt+o,G,np,q);
       const double *mm=mass+c*q*q,*vv=vis+c*q*q;const long *I=ix+c*q*H;
       for(int s=0;s<(a==b?1:2);s++){long a1=s?b:a,b1=s?a:b;double d=DT[a1*H+b1],n=(a==b)?nu:0.;
         for(long i=0;i<q;i++){long r=I[i*H+a1];if(r<0)continue;double *sr=S+r*W;for(long j=0;j<q;j++){long k=I[j*H+b1];if(k>=0)sr[k]+=M[i*q+j]+d*mm[i*q+j]+n*vv[i*q+j];}}}
     }}
   free(G);free(M);}
  free(mass);free(vis);
}
/* lower band (kl+1) x n of  cm int u.v + cv int om om_v : ab[r-c][c], one harmonic, element matrices of nc cells, positions ix (nc x q) */
void bandm(double *ab,long n,long nc,long np,long q,const long *ix,const double *wr,const double *wt,const double *wo,const double *ur,const double *ut,const double *om,double cm,double cv){
  double *mass=calloc(nc*q*q,8),*vis=calloc(nc*q*q,8);
  #pragma omp parallel for schedule(static)
  for(long c=0;c<nc;c++){long o=c*np*q;mtm(mass+c*q*q,wr+o,ur+o,np,q);mtm(mass+c*q*q,wt+o,ut+o,np,q);mtm(vis+c*q*q,wo+o,om+o,np,q);}
  for(long c=0;c<nc;c++){const long *I=ix+c*q;const double *m=mass+c*q*q,*v=vis+c*q*q;for(long i=0;i<q;i++){long r=I[i];if(r<0)continue;for(long j=0;j<q;j++){long s=I[j];if(s<0||s>r)continue;ab[(r-s)*n+s]+=cm*m[i*q+j]+cv*v[i*q+j];}}}
  free(mass);free(vis);
}
