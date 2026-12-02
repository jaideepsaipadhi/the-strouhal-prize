/* batched linear strip stepper (port of strip.py rhs, non-conservative form) : RK4, FFT Biot-Savart
   input file: long nx,ny,K,NV,NS ; double h,Om,nu,t0,dt ; then for k=0..K: Ure,Uim,Vre,Vim,WXre,WXim,WYre,WYim (nx*ny each);
   mask hold (nx*ny doubles: 1=hold fixed) ; Z (NV*nx*ny doubles).  output: Z after NS steps */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef double complex fftw_complex; typedef struct fftw_plan_s *fftw_plan;
extern fftw_plan fftw_plan_dft_r2c_2d(int,int,double*,fftw_complex*,unsigned); extern fftw_plan fftw_plan_dft_c2r_2d(int,int,fftw_complex*,double*,unsigned);
extern void fftw_execute(const fftw_plan); extern void *fftw_malloc(size_t);
#define FFTW_ESTIMATE (1U << 6)
static long nx,ny,K,NV,NS,N,px,py; static double h,Om,nu;
static double *U[64][2],*V[64][2],*WX[64][2],*WY[64][2],*hold;
static double *pad,*Ut,*Vt,*WXt,*WYt; static fftw_complex *spec,*FKX,*FKY; static fftw_plan pf,pbx;
static double *ux,*uy; static fftw_complex *tmpc;
static void base_at(double t){ for(long i=0;i<N;i++){ Ut[i]=U[0][0][i]; Vt[i]=V[0][0][i]; WXt[i]=WX[0][0][i]; WYt[i]=WY[0][0][i]; }
  for(long k=1;k<=K;k++){ double c=cos(k*Om*t), s=sin(k*Om*t);
    for(long i=0;i<N;i++){ Ut[i]+=2*(U[k][0][i]*c-U[k][1][i]*s); Vt[i]+=2*(V[k][0][i]*c-V[k][1][i]*s); WXt[i]+=2*(WX[k][0][i]*c-WX[k][1][i]*s); WYt[i]+=2*(WY[k][0][i]*c-WY[k][1][i]*s);} } }
static void bs(const double *z){ long nc=py/2+1; memset(pad,0,px*py*8); for(long i=0;i<nx;i++) for(long j=0;j<ny;j++) pad[i*py+j]=z[i*ny+j];
  fftw_execute(pf); for(long i=0;i<px*nc;i++) tmpc[i]=spec[i]*FKY[i]; /* v */
  for(long i=0;i<px*nc;i++) spec[i]*=FKX[i]; fftw_execute(pbx); for(long i=0;i<nx;i++) for(long j=0;j<ny;j++) ux[i*ny+j]=pad[i*py+j]/(px*py);
  memcpy(spec,tmpc,px*nc*sizeof(fftw_complex)); fftw_execute(pbx); for(long i=0;i<nx;i++) for(long j=0;j<ny;j++) uy[i*ny+j]=pad[i*py+j]/(px*py); }
static inline double d1x(const double *f,long i,long j){ if(i>=2&&i<nx-2) return (-f[(i+2)*ny+j]+8*f[(i+1)*ny+j]-8*f[(i-1)*ny+j]+f[(i-2)*ny+j])/(12*h);
  if(i==0) return (f[ny+j]-f[j])/h; if(i==nx-1) return (f[i*ny+j]-f[(i-1)*ny+j])/h; return (f[(i+1)*ny+j]-f[(i-1)*ny+j])/(2*h); }
static inline double d1y(const double *f,long i,long j){ if(j>=2&&j<ny-2) return (-f[i*ny+j+2]+8*f[i*ny+j+1]-8*f[i*ny+j-1]+f[i*ny+j-2])/(12*h);
  if(j==0) return (f[i*ny+1]-f[i*ny])/h; if(j==ny-1) return (f[i*ny+j]-f[i*ny+j-1])/h; return (f[i*ny+j+1]-f[i*ny+j-1])/(2*h); }
static inline double lap(const double *f,long i,long j){ if(i<1||i>nx-2||j<1||j>ny-2) return 0;
  if(i>=2&&i<nx-2&&j>=2&&j<ny-2){ const double *c=f+i*ny+j; return (-c[2*ny]+16*c[ny]-30*c[0]+16*c[-ny]-c[-2*ny]-c[2]+16*c[1]-30*c[0]+16*c[-1]-c[-2])/(12*h*h);}
  const double *c=f+i*ny+j; return (c[ny]+c[-ny]+c[1]+c[-1]-4*c[0])/(h*h); }
static void rhs(const double *z,double t,double *r){ base_at(t); bs(z);
  for(long i=0;i<nx;i++) for(long j=0;j<ny;j++){ long q=i*ny+j;
    r[q]=-(Ut[q]*d1x(z,i,j)+Vt[q]*d1y(z,i,j))+nu*lap(z,i,j)-(ux[q]*WXt[q]+uy[q]*WYt[q]); }
  for(long j=0;j<ny;j++){ r[j]=0; r[(nx-1)*ny+j]=-(Ut[(nx-1)*ny+j]*(z[(nx-1)*ny+j]-z[(nx-2)*ny+j])/h); }
  for(long i=0;i<nx;i++){ r[i*ny]=0; r[i*ny+ny-1]=0; }
  for(long q=0;q<N;q++) if(hold[q]!=0) r[q]=0; }
static double *rd(FILE*f,long n){ double*a=malloc(n*8); if(fread(a,8,n,f)!=(size_t)n){fprintf(stderr,"short\n");exit(1);} return a; }
int main(int argc,char**argv){ FILE*f=fopen(argv[1],"rb"); long hd[5]; fread(hd,8,5,f); nx=hd[0];ny=hd[1];K=hd[2];NV=hd[3];NS=hd[4]; N=nx*ny;
  double pr[5]; fread(pr,8,5,f); h=pr[0];Om=pr[1];nu=pr[2]; double t0=pr[3],dt=pr[4];
  for(long k=0;k<=K;k++){ for(int c=0;c<2;c++) U[k][c]=rd(f,N); for(int c=0;c<2;c++) V[k][c]=rd(f,N); for(int c=0;c<2;c++) WX[k][c]=rd(f,N); for(int c=0;c<2;c++) WY[k][c]=rd(f,N); }
  hold=rd(f,N); double *Z=rd(f,NV*N); fclose(f);
  px=2*nx; py=2*ny; long nc=py/2+1; pad=fftw_malloc(px*py*8); spec=fftw_malloc(px*nc*sizeof(fftw_complex)); tmpc=fftw_malloc(px*nc*sizeof(fftw_complex));
  FKX=fftw_malloc(px*nc*sizeof(fftw_complex)); FKY=fftw_malloc(px*nc*sizeof(fftw_complex));
  pf=fftw_plan_dft_r2c_2d(px,py,pad,spec,FFTW_ESTIMATE); pbx=fftw_plan_dft_c2r_2d(px,py,spec,pad,FFTW_ESTIMATE);
  /* kernels */ for(long i=0;i<px;i++) for(long j=0;j<py;j++){ double X=(i<nx?i:i-px)*h, Y=(j<ny?j:j-py)*h, r2=X*X+Y*Y; pad[i*py+j]=(r2==0)?0:-Y/(2*M_PI*r2)*h*h; }
  fftw_execute(pf); memcpy(FKX,spec,px*nc*sizeof(fftw_complex));
  for(long i=0;i<px;i++) for(long j=0;j<py;j++){ double X=(i<nx?i:i-px)*h, Y=(j<ny?j:j-py)*h, r2=X*X+Y*Y; pad[i*py+j]=(r2==0)?0:X/(2*M_PI*r2)*h*h; }
  fftw_execute(pf); memcpy(FKY,spec,px*nc*sizeof(fftw_complex));
  Ut=malloc(N*8);Vt=malloc(N*8);WXt=malloc(N*8);WYt=malloc(N*8);ux=malloc(N*8);uy=malloc(N*8);
  double *k1=malloc(N*8),*k2=malloc(N*8),*k3=malloc(N*8),*k4=malloc(N*8),*w=malloc(N*8);
  for(long v=0;v<NV;v++){ double *z=Z+v*N; double t=t0;
    for(long s=0;s<NS;s++){ rhs(z,t,k1); for(long q=0;q<N;q++) w[q]=z[q]+dt/2*k1[q]; rhs(w,t+dt/2,k2); for(long q=0;q<N;q++) w[q]=z[q]+dt/2*k2[q];
      rhs(w,t+dt/2,k3); for(long q=0;q<N;q++) w[q]=z[q]+dt*k3[q]; rhs(w,t+dt,k4); for(long q=0;q<N;q++) z[q]+=dt/6*(k1[q]+2*k2[q]+2*k3[q]+k4[q]); t+=dt; } }
  FILE*o=fopen(argv[2],"wb"); fwrite(Z,8,NV*N,o); fclose(o); return 0; }
