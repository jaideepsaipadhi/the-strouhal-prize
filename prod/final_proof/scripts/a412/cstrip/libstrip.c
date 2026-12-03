/* libstrip: batched linear strip stepper as a shared library (port of strip.py, both rhs forms), RK4.
   ls_init(nx,ny,K,h,Om,nu,cons,B,bsmask,ownmask): B = (K+1) x 10 x N doubles:
      Ure,Uim,Vre,Vim,WXre,WXim,WYre,WYim,Wre,Wim   (harmonic k; field(t)=re0 + 2 Re sum_k (re+i im) e^{ik Om t})
   bsmask, ownmask: N doubles or NULL.
   ls_step(Z,NV,t,dt,UE,VE,lost): Z (NV x N) advanced one RK4 step in place (all nodes, like strip.step);
      UE,VE: NV x N external velocity (or NULL); lost: NV doubles (cons mode steplost), may be NULL. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef double complex fftw_complex; typedef struct fftw_plan_s *fftw_plan;
extern fftw_plan fftw_plan_dft_r2c_2d(int,int,double*,fftw_complex*,unsigned); extern fftw_plan fftw_plan_dft_c2r_2d(int,int,fftw_complex*,double*,unsigned);
extern void fftw_execute(const fftw_plan); extern void *fftw_malloc(size_t);
#define FFTW_ESTIMATE (1U << 6)
#define FFTW_MEASURE (0U)
static long nx,ny,K,N,px,py,nc; static double h,Om,nu; static int CONS;
static const double *B; static double *bsm,*own;
static double *Ut,*Vt,*WXt,*WYt,*Wt,*pad,*ux,*uy,*fx,*fy,*Fx,*Fy,*zm; static fftw_complex *spec,*tmpc,*FKX,*FKY; static fftw_plan pf,pbx;
static double *S1,*S2,*S3,*S4,*Wk; static long cap=0;
#define BF(k,c) (B+((k)*10+(c))*N)
static void base_at(double t){ for(long i=0;i<N;i++){ Ut[i]=BF(0,0)[i]; Vt[i]=BF(0,2)[i]; WXt[i]=BF(0,4)[i]; WYt[i]=BF(0,6)[i]; Wt[i]=BF(0,8)[i]; }
  for(long k=1;k<=K;k++){ double c=cos(k*Om*t), s=sin(k*Om*t);
    const double *a0=BF(k,0),*a1=BF(k,1),*b0=BF(k,2),*b1=BF(k,3),*c0=BF(k,4),*c1=BF(k,5),*d0=BF(k,6),*d1=BF(k,7),*e0=BF(k,8),*e1=BF(k,9);
    for(long i=0;i<N;i++){ Ut[i]+=2*(a0[i]*c-a1[i]*s); Vt[i]+=2*(b0[i]*c-b1[i]*s); WXt[i]+=2*(c0[i]*c-c1[i]*s); WYt[i]+=2*(d0[i]*c-d1[i]*s); Wt[i]+=2*(e0[i]*c-e1[i]*s);} } }
static void bs(const double *z){ memset(pad,0,px*py*8);
  for(long i=0;i<nx;i++) for(long j=0;j<ny;j++) pad[i*py+j]=bsm? z[i*ny+j]*bsm[i*ny+j] : z[i*ny+j];
  fftw_execute(pf); for(long i=0;i<px*nc;i++) tmpc[i]=spec[i]*FKY[i];
  for(long i=0;i<px*nc;i++) spec[i]*=FKX[i]; fftw_execute(pbx); for(long i=0;i<nx;i++) for(long j=0;j<ny;j++) ux[i*ny+j]=pad[i*py+j]/(px*py);
  memcpy(spec,tmpc,px*nc*sizeof(fftw_complex)); fftw_execute(pbx); for(long i=0;i<nx;i++) for(long j=0;j<ny;j++) uy[i*ny+j]=pad[i*py+j]/(px*py); }
/* np.gradient semantics at edges: one-sided first order at ends, central 2nd order at 1 and n-2, 4th order inside */
static inline double d1x(const double *f,long i,long j){ if(i>=2&&i<nx-2) return (-f[(i+2)*ny+j]+8*f[(i+1)*ny+j]-8*f[(i-1)*ny+j]+f[(i-2)*ny+j])/(12*h);
  if(i==0) return (f[ny+j]-f[j])/h; if(i==nx-1) return (f[i*ny+j]-f[(i-1)*ny+j])/h; return (f[(i+1)*ny+j]-f[(i-1)*ny+j])/(2*h); }
static inline double d1y(const double *f,long i,long j){ if(j>=2&&j<ny-2) return (-f[i*ny+j+2]+8*f[i*ny+j+1]-8*f[i*ny+j-1]+f[i*ny+j-2])/(12*h);
  if(j==0) return (f[i*ny+1]-f[i*ny])/h; if(j==ny-1) return (f[i*ny+j]-f[i*ny+j-1])/h; return (f[i*ny+j+1]-f[i*ny+j-1])/(2*h); }
static inline double lap(const double *f,long i,long j){ if(i<1||i>nx-2||j<1||j>ny-2) return 0; const double *c=f+i*ny+j;
  if(i>=2&&i<nx-2&&j>=2&&j<ny-2) return (-c[2*ny]+16*c[ny]-30*c[0]+16*c[-ny]-c[-2*ny]-c[2]+16*c[1]-30*c[0]+16*c[-1]-c[-2])/(12*h*h);
  return (c[ny]+c[-ny]+c[1]+c[-1]-4*c[0])/(h*h); }
/* rhs for one vector; base already at t. returns lostrate (cons) */
static double rhs(const double *z,const double *ue,const double *ve,double *r){
  bs(z); if(ue) for(long q=0;q<N;q++){ ux[q]+=ue[q]; uy[q]+=ve[q]; }
  double lr=0;
  if(!CONS){
    for(long i=0;i<nx;i++) for(long j=0;j<ny;j++){ long q=i*ny+j; r[q]=-(Ut[q]*d1x(z,i,j)+Vt[q]*d1y(z,i,j))+nu*lap(z,i,j)-(ux[q]*WXt[q]+uy[q]*WYt[q]); }
  } else {
    for(long q=0;q<N;q++){ fx[q]=Ut[q]*z[q]+ux[q]*Wt[q]; fy[q]=Vt[q]*z[q]+uy[q]*Wt[q]; r[q]=0; }
    for(long i=0;i<nx-1;i++) for(long j=0;j<ny;j++){ long q=i*ny+j; Fx[q]=0.5*(fx[q+ny]+fx[q])-nu*(z[q+ny]-z[q])/h; }      /* Fx: (nx-1) x ny */
    for(long i=0;i<nx;i++) for(long j=0;j<ny-1;j++){ long q=i*ny+j; Fy[i*(ny-1)+j]=0.5*(fy[q+1]+fy[q])-nu*(z[q+1]-z[q])/h; }   /* Fy: nx x (ny-1) */
    for(long i=1;i<nx-1;i++) for(long j=0;j<ny;j++) r[i*ny+j]-=(Fx[i*ny+j]-Fx[(i-1)*ny+j])/h;
    for(long i=0;i<nx;i++) for(long j=1;j<ny-1;j++) r[i*ny+j]-=(Fy[i*(ny-1)+j]-Fy[i*(ny-1)+j-1])/h;
    double s=0;
    for(long j=1;j<ny-1;j++){ double o1=own?own[1*ny+j]:1, o2=own?own[(nx-2)*ny+j]:1; s+=-Fx[0*ny+j]*o1+Fx[(nx-2)*ny+j]*o2; }
    for(long i=1;i<nx-2;i++){ double o1=own?own[i*ny+ny-2]:1, o2=own?own[i*ny+1]:1; s+=Fy[i*(ny-1)+ny-2]*o1-Fy[i*(ny-1)+0]*o2; }
    lr=h*s;
  }
  for(long j=0;j<ny;j++) r[j]=0;
  for(long i=0;i<nx;i++){ r[i*ny]=0; r[i*ny+ny-1]=0; }
  for(long j=0;j<ny;j++){ long q=(nx-1)*ny+j; r[q]=-(Ut[q]*(z[q]-z[q-ny])/h); }
  return lr; }
static long smooth(long n){ for(;;n++){ long m=n; while(m%2==0)m/=2; while(m%3==0)m/=3; while(m%5==0)m/=5; if(m==1) return n; } }
int ls_init(long nx_,long ny_,long K_,double h_,double Om_,double nu_,int cons,const double *B_,const double *bsmask,const double *ownmask){
  nx=nx_;ny=ny_;K=K_;h=h_;Om=Om_;nu=nu_;CONS=cons;N=nx*ny; B=B_;
  if(bsmask){ bsm=malloc(N*8); memcpy(bsm,bsmask,N*8);} else bsm=NULL;
  if(ownmask){ own=malloc(N*8); memcpy(own,ownmask,N*8);} else own=NULL;
  px=smooth(2*nx-1); py=smooth(2*ny-1); nc=py/2+1; pad=fftw_malloc(px*py*8); spec=fftw_malloc(px*nc*sizeof(fftw_complex)); tmpc=fftw_malloc(px*nc*sizeof(fftw_complex));
  FKX=fftw_malloc(px*nc*sizeof(fftw_complex)); FKY=fftw_malloc(px*nc*sizeof(fftw_complex));
  pf=fftw_plan_dft_r2c_2d(px,py,pad,spec,FFTW_MEASURE); pbx=fftw_plan_dft_c2r_2d(px,py,spec,pad,FFTW_MEASURE);
  for(long i=0;i<px;i++) for(long j=0;j<py;j++){ double X=(i<nx?i:i-px)*h, Y=(j<ny?j:j-py)*h, r2=X*X+Y*Y; pad[i*py+j]=(r2==0)?0:-Y/(2*M_PI*r2)*h*h; }
  fftw_execute(pf); memcpy(FKX,spec,px*nc*sizeof(fftw_complex));
  for(long i=0;i<px;i++) for(long j=0;j<py;j++){ double X=(i<nx?i:i-px)*h, Y=(j<ny?j:j-py)*h, r2=X*X+Y*Y; pad[i*py+j]=(r2==0)?0:X/(2*M_PI*r2)*h*h; }
  fftw_execute(pf); memcpy(FKY,spec,px*nc*sizeof(fftw_complex));
  Ut=malloc(N*8);Vt=malloc(N*8);WXt=malloc(N*8);WYt=malloc(N*8);Wt=malloc(N*8);ux=malloc(N*8);uy=malloc(N*8);fx=malloc(N*8);fy=malloc(N*8);Fx=malloc(N*8);Fy=malloc(N*8);
  return 0; }
static void ensure(long NV){ if(NV<=cap) return; free(S1);free(S2);free(S3);free(S4);free(Wk); cap=NV; S1=malloc(NV*N*8);S2=malloc(NV*N*8);S3=malloc(NV*N*8);S4=malloc(NV*N*8);Wk=malloc(NV*N*8); }
void ls_step(double *Z,long NV,double t,double dt,const double *UE,const double *VE,double *lost){
  ensure(NV); double *L=calloc(NV*4,8);
  #define UEv(v) (UE?UE+(v)*N:NULL)
  #define VEv(v) (VE?VE+(v)*N:NULL)
  base_at(t); for(long v=0;v<NV;v++) L[v*4+0]=rhs(Z+v*N,UEv(v),VEv(v),S1+v*N);
  base_at(t+dt/2);
  for(long v=0;v<NV;v++){ double *w=Wk+v*N,*z=Z+v*N,*k1=S1+v*N; for(long q=0;q<N;q++) w[q]=z[q]+dt/2*k1[q]; L[v*4+1]=rhs(w,UEv(v),VEv(v),S2+v*N); }
  for(long v=0;v<NV;v++){ double *w=Wk+v*N,*z=Z+v*N,*k2=S2+v*N; for(long q=0;q<N;q++) w[q]=z[q]+dt/2*k2[q]; L[v*4+2]=rhs(w,UEv(v),VEv(v),S3+v*N); }
  base_at(t+dt);
  for(long v=0;v<NV;v++){ double *w=Wk+v*N,*z=Z+v*N,*k3=S3+v*N; for(long q=0;q<N;q++) w[q]=z[q]+dt*k3[q]; L[v*4+3]=rhs(w,UEv(v),VEv(v),S4+v*N); }
  for(long v=0;v<NV;v++){ double *z=Z+v*N,*a=S1+v*N,*b=S2+v*N,*c=S3+v*N,*d=S4+v*N; for(long q=0;q<N;q++) z[q]+=dt/6*(a[q]+2*b[q]+2*c[q]+d[q]);
    if(lost) lost[v]=dt/6*(L[v*4]+2*L[v*4+1]+2*L[v*4+2]+L[v*4+3]); }
  free(L); }

/* 728: adjoint of the cons-form strip step w.r.t. sum_q a_q b_q (plain l2 on the grid), inputs (z, ue, ve), outputs (z', lost). */
static double *Gx,*Gy,*gfx,*gfy,*gux,*guy;
static void bsT(double *zb){   /* zb += bsm * K^T(gux,guy); K odd => K^T = -K */
  memset(pad,0,px*py*8); for(long i=0;i<nx;i++) for(long j=0;j<ny;j++) pad[i*py+j]=gux[i*ny+j];
  fftw_execute(pf); for(long i=0;i<px*nc;i++) tmpc[i]=spec[i]*FKX[i];
  memset(pad,0,px*py*8); for(long i=0;i<nx;i++) for(long j=0;j<ny;j++) pad[i*py+j]=guy[i*ny+j];
  fftw_execute(pf); for(long i=0;i<px*nc;i++) spec[i]=spec[i]*FKY[i]+tmpc[i]; fftw_execute(pbx);
  for(long i=0;i<nx;i++) for(long j=0;j<ny;j++){ long q=i*ny+j; zb[q]-=(bsm?bsm[q]:1)*pad[i*py+j]/(px*py); } }
/* given rbar (N) and lbar: zb += R^T, ueb/veb += (if non-NULL). base at t already. */
static void rhsT(const double *rb,double lb,double *zb,double *ueb,double *veb){
  if(!CONS){ fprintf(stderr,"rhsT: cons only\n"); exit(1); }
  if(!Gx){ Gx=malloc(N*8); Gy=malloc(N*8); gfx=malloc(N*8); gfy=malloc(N*8); gux=malloc(N*8); guy=malloc(N*8); }
  memset(Gx,0,N*8); memset(Gy,0,N*8);
  for(long j=0;j<ny;j++){ long q=(nx-1)*ny+j; double c=Ut[q]*rb[q]/h; zb[q]-=c; zb[q-ny]+=c; }
  for(long i=1;i<nx-1;i++) for(long j=1;j<ny-1;j++){ double m=rb[i*ny+j]; Gx[i*ny+j]-=m/h; Gx[(i-1)*ny+j]+=m/h; Gy[i*(ny-1)+j]-=m/h; Gy[i*(ny-1)+j-1]+=m/h; }
  if(lb!=0){ for(long j=1;j<ny-1;j++){ double o1=own?own[1*ny+j]:1, o2=own?own[(nx-2)*ny+j]:1; Gx[j]-=h*lb*o1; Gx[(nx-2)*ny+j]+=h*lb*o2; }
    for(long i=1;i<nx-2;i++){ double o1=own?own[i*ny+ny-2]:1, o2=own?own[i*ny+1]:1; Gy[i*(ny-1)+ny-2]+=h*lb*o1; Gy[i*(ny-1)]-=h*lb*o2; } }
  memset(gfx,0,N*8); memset(gfy,0,N*8);
  for(long i=0;i<nx-1;i++) for(long j=0;j<ny;j++){ long q=i*ny+j; double g=Gx[q]; gfx[q+ny]+=0.5*g; gfx[q]+=0.5*g; zb[q+ny]-=nu*g/h; zb[q]+=nu*g/h; }
  for(long i=0;i<nx;i++) for(long j=0;j<ny-1;j++){ long q=i*ny+j; double g=Gy[i*(ny-1)+j]; gfy[q+1]+=0.5*g; gfy[q]+=0.5*g; zb[q+1]-=nu*g/h; zb[q]+=nu*g/h; }
  for(long q=0;q<N;q++){ zb[q]+=Ut[q]*gfx[q]+Vt[q]*gfy[q]; gux[q]=Wt[q]*gfx[q]; guy[q]=Wt[q]*gfy[q]; }
  if(ueb) for(long q=0;q<N;q++){ ueb[q]+=gux[q]; veb[q]+=guy[q]; }
  bsT(zb); }
/* ZB (NV x N): in zbar', out zbar.  UEB/VEB (NV x N) accumulated (+=) if non-NULL.  LB: NV lost-bars or NULL. */
void ls_stepT(double *ZB,long NV,double t,double dt,double *UEB,double *VEB,const double *LB){
  double *kb=malloc(N*8),*w1=malloc(N*8),*w2=malloc(N*8),*w3=malloc(N*8);
  for(long v=0;v<NV;v++){ double *z=ZB+v*N,*ue=UEB?UEB+v*N:NULL,*ve=VEB?VEB+v*N:NULL; double lb=LB?LB[v]:0;
    memset(w3,0,N*8); base_at(t+dt); for(long q=0;q<N;q++) kb[q]=dt/6*z[q]; rhsT(kb,dt/6*lb,w3,ue,ve);           /* w4bar */
    memset(w2,0,N*8); base_at(t+dt/2); for(long q=0;q<N;q++) kb[q]=dt/3*z[q]+dt*w3[q]; rhsT(kb,dt/3*lb,w2,ue,ve);  /* w3bar */
    memset(w1,0,N*8); for(long q=0;q<N;q++) kb[q]=dt/3*z[q]+dt/2*w2[q]; rhsT(kb,dt/3*lb,w1,ue,ve);              /* w2bar */
    for(long q=0;q<N;q++){ z[q]+=w3[q]+w2[q]+w1[q]; kb[q]=dt/6*(z[q]-w3[q]-w2[q]-w1[q])+dt/2*w1[q]; }
    base_at(t); rhsT(kb,dt/6*lb,z,ue,ve); }
  free(kb);free(w1);free(w2);free(w3); }
