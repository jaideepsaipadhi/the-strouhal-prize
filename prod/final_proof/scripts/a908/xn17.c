/* 917: guaranteed upper bounds for the norms of the 35 rotated solutions y_a on the cells (e,n) of the common mesh ; one thread per radial cell.
   On a cell: p = psi_x , q = psi_rho (for every a and every real time component), v = ( p/Theta_x , q - T p )/r , T = Theta_rho/Theta_x.
   Values at Q x Q Gauss nodes (Q = 8) ; Chebyshev coefficients of p and q (exact, they are polynomials) give majorants on Bernstein ellipses.
   out (per cell): L4[3]: (Gauss sum)of f^2 for f = |y_1|^2, |y_2|^2, sum_{a>=3}|y_a|^2 ; L4e[3]: bounds of the interpolation error of f (maximum norm, with the weight) ; MX: bound of sup over cell and time of sum_a |y_a|^2 ;
   G2, Gt: Gram matrices (Gauss sums) of y and d_t y ; Gte: sum over the cells of (area) (error)^2 for d_t y */
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <immintrin.h>
#define Q 8
#define P 12
#define NR_ 5
typedef __m512d V;
#define S1 _mm512_set1_pd
#define FM _mm512_fmadd_pd
static const double RHO[NR_]={4,6,10,16,24};
/* ng groups ; per group: nc components with index cc, coefficients c (nc,ns,NR,NXg) ; the component k uses the angular splines of the type ty[k]: jx (types,nx) , BX (types,nx,2,P,Q) , XX (types,nx,2,P,16) ; NX = largest NXg ; i0 (NE) first radial spline or -1 ; BR (NE,2,Q,P): values and rho-derivatives at the nodes ; XR (NE,2,P,P): the same as Chebyshev coefficients */
void near(int e0,int e1,int ns,int nx,int ng,const int*nc,const int**cc,const double**c,const int*NR,int NX,const int*NXg,const int*ty,const int**i0,const double**BR,const double**XR,const int*jx,const double*BX,const double*XX,
 const double*rinv,const double*tx,const double*ht,const double*GM,const double*hr,double hx,const double*w,int NT,const double*TT,const double*TQ,double Lam,double Om,int nk,double*L4,double*L4e,double*MX,double*G2,double*Gt,double*Gte,int gram,const double*sn,const double*cn,double*MB)
/* rinv (NE,Q) ; tx, ht (NE,Q,nx,Q) ; GM (NE,nx,2,NR_,6): majorants of 1/Theta_x, T, Theta_x, 1/r, sin theta, cos theta ; sn, cn (NE,Q,nx,Q): sin, cos at the nodes ; MB: bound of sup r^2 sum_a (y-component of y_a)^2 ; TT (nk,NT) ; TQ (Q,Q): Chebyshev coefficients of the interpolant */
{
  double WP[NR_][16];for(int i=0;i<NR_;i++)for(int p=0;p<16;p++)WP[i][p]=p<P?.5*(pow(RHO[i],p)+pow(RHO[i],-p)):0;
  double ER[NR_];for(int i=0;i<NR_;i++)ER[i]=2*pow(RHO[i],-(Q-1))/(RHO[i]-1);
  #pragma omp parallel
  {
  size_t nrv=(size_t)ns*nk*2*NX;double*RV=aligned_alloc(64,sizeof(double)*nrv*Q+64),*RX=aligned_alloc(64,sizeof(double)*nrv*P+64);double*VV=aligned_alloc(64,sizeof(double)*(size_t)ns*nk*2*Q*Q);double*mj=malloc(sizeof(double)*(size_t)ns*nk*2*2*(NR_+1));double*A=aligned_alloc(64,sizeof(double)*(size_t)2*Q*Q*((ns+7)/8*8));
  double*g2=calloc((size_t)ns*ns,8),*gt=calloc((size_t)ns*ns,8),gte=0;
  #pragma omp for schedule(dynamic,1)
  for(int e=e0;e<e1;e++)
  {
    char act[64]={0};
    for(int ig=0;ig<ng;ig++){int i=i0[ig][e];if(i<0)continue;const double*br=BR[ig]+(size_t)e*2*Q*P,*xr=XR[ig]+(size_t)e*2*P*P;
      for(int ic=0;ic<nc[ig];ic++){int k=cc[ig][ic];act[k]=1;for(int s=0;s<ns;s++){const int NG=NXg[ig];const double*C=c[ig]+(((size_t)ic*ns+s)*NR[ig]+i)*NG;
        for(int d=0;d<2;d++){for(int q=0;q<Q;q++){double*o=RV+((((size_t)s*nk+k)*2+d)*Q+q)*NX;memset(o,0,sizeof(double)*NX);for(int a=0;a<P;a++){double z=br[(d*Q+q)*P+a];const double*ci=C+(size_t)a*NG;for(int j=0;j<NG;j++)o[j]+=z*ci[j];}}
          for(int q=0;q<P;q++){double*o=RX+((((size_t)s*nk+k)*2+d)*P+q)*NX;memset(o,0,sizeof(double)*NX);for(int a=0;a<P;a++){double z=xr[(d*P+q)*P+a];const double*ci=C+(size_t)a*NG;for(int j=0;j<NG;j++)o[j]+=z*ci[j];}}}}}}
    int al[64],na=0;for(int k=0;k<nk;k++)if(act[k])al[na++]=k;if(!na)continue;
    for(int n=0;n<nx;n++)
    {
                                   /* bx (2,P,Q): values and derivatives ; xx (2,P,16): Chebyshev coefficients */
      V ri[Q],tx1[Q],h_[Q],wt[Q],sf[Q];for(int q=0;q<Q;q++){V t=_mm512_loadu_pd(tx+(((size_t)e*Q+q)*nx+n)*Q);h_[q]=_mm512_loadu_pd(ht+(((size_t)e*Q+q)*nx+n)*Q);tx1[q]=_mm512_div_pd(S1(1.),t);ri[q]=S1(rinv[(size_t)e*Q+q]);
        wt[q]=S1(2*hr[e]*hx*w[q]/4)*_mm512_loadu_pd(w);sf[q]=_mm512_sqrt_pd(t)*ri[q];}
      for(int s=0;s<ns;s++)for(int ia=0;ia<na;ia++){int k=al[ia];const size_t tn=(size_t)ty[k]*nx+n;const double*bx=BX+tn*2*P*Q,*xx=XX+tn*2*P*16;const int j0=jx[tn];const double*r0=RV+(((size_t)s*nk+k)*2)*Q*NX,*r1=r0+(size_t)Q*NX;V*o=(V*)(VV+((size_t)s*na+ia)*2*Q*Q);
        for(int q=0;q<Q;q++){V a=S1(0.),b=a;const double*x0=r0+(size_t)q*NX+j0,*x1=r1+(size_t)q*NX+j0;for(int j=0;j<P;j++){a=FM(S1(x0[j]),_mm512_loadu_pd(bx+(P+j)*Q),a);b=FM(S1(x1[j]),_mm512_loadu_pd(bx+j*Q),b);}
          o[q]=a*tx1[q];o[Q+q]=b-h_[q]*a;}                                                                         /* v r: components p/Theta_x , q - T p */
        const double*y0=RX+(((size_t)s*nk+k)*2)*P*NX,*y1=y0+(size_t)P*NX;double*M=mj+((size_t)s*na+ia)*2*2*(NR_+1);memset(M,0,sizeof(double)*4*(NR_+1));V qa[2][2]={{S1(0.),S1(0.)},{S1(0.),S1(0.)}};double cp[2][16]={{0}};
        for(int p=0;p<P;p++)for(int d=0;d<2;d++){const double*x=(d?y1:y0)+(size_t)p*NX+j0;V a=S1(0.),b=a;const double*xb=xx+(size_t)(d?0:1)*P*16;for(int j=0;j<P;j++){V z=S1(x[j]);a=FM(z,_mm512_loadu_pd(xb+j*16),a);b=FM(z,_mm512_loadu_pd(xb+j*16+8),b);}
          a=_mm512_abs_pd(a);b=_mm512_abs_pd(b);qa[d][0]+=a;qa[d][1]+=b;cp[d][p]=_mm512_reduce_add_pd(a+b);}
        for(int d=0;d<2;d++){double*m0=M+d*2*(NR_+1);for(int i=0;i<NR_;i++){double a=0;for(int p=0;p<P;p++)a+=WP[i][p]*cp[d][p];m0[i]=a;m0[NR_+1+i]=_mm512_reduce_add_pd(qa[d][0]*_mm512_loadu_pd(WP[i])+qa[d][1]*_mm512_loadu_pd(WP[i]+8));}
          double a=0;for(int p=0;p<P;p++)a+=cp[d][p];m0[NR_]=a;}
      }
      /* majorants: for the direction md and the ellipse R: F[c] of f with the weight (1/r) Theta_x^(1/2) ; g without weight, with 1/r^2 ; d_t y with the weight Theta_x^(1/2) (per a, squared) */
      double e4[3]={0},eg=0,egt=0,eb=0;const double L1=1+Lam,L2=Lam*(1+Lam);
      for(int md=0;md<2;md++){double b4[3]={1e300,1e300,1e300},bg=1e300,bt=1e300,bb=1e300;
        for(int i=0;i<NR_;i++){const double*G=GM+((((size_t)e*nx+n)*2+md)*NR_+i)*6;double F[3]={0},ft=0,fb=0;
          for(int s=0;s<ns;s++){double vr=0,vt=0,dt=0;for(int ia=0;ia<na;ia++){int k=al[ia];const double*M=mj+((size_t)s*na+ia)*2*2*(NR_+1);double p=M[md*(NR_+1)+i],q=M[(2+md)*(NR_+1)+i],a=p*G[0],b=q+G[1]*p;int kk=(k+1)/2;double sc;
              if(k==0){vr+=a;vt+=b;}else if(k%2==1){const double*N=(ia+1<na&&al[ia+1]==k+1)?mj+((size_t)s*na+ia+1)*2*2*(NR_+1):0;double p2=N?N[md*(NR_+1)+i]:0,q2=N?N[(2+md)*(NR_+1)+i]:0,a2=p2*G[0],b2=q2+G[1]*p2;vr+=sqrt(2*(a*a+a2*a2));vt+=sqrt(2*(b*b+b2*b2));sc=kk*Om;dt+=sc*sc*(a*a+a2*a2+b*b+b2*b2);}}
            F[s<2?s:2]+=vr*vr+vt*vt;ft+=dt;double u=vr*G[4]+vt*G[5];fb+=u*u;}
          double x=ER[i],wg=G[3]*sqrt(G[2]);for(int c_=0;c_<3;c_++)b4[c_]=fmin(b4[c_],F[c_]*wg*x);bg=fmin(bg,(F[0]+F[1]+F[2])*G[3]*G[3]*x);bt=fmin(bt,sqrt(ft*G[2])*x);bb=fmin(bb,fb*x);}
        double L=md?L2:L1;for(int c_=0;c_<3;c_++)e4[c_]+=L*b4[c_];eg+=L*bg;egt+=L*bt;eb+=L*bb;}
      /* amplitudes for the maximum over the time (coefficient sums, R = 1) */
      double am[3]={0};{const double*G=GM+(((size_t)e*nx+n)*2)*NR_*6,*H=G+NR_*6;double t0=fmin(G[0],H[0]),T0=fmin(G[1],H[1]),r0=fmin(G[3],H[3]);double q_[32]={0};for(int s=0;s<ns;s++)for(int ia=0;ia<na;ia++){const double*M=mj+((size_t)s*na+ia)*2*2*(NR_+1);double p=M[NR_]*t0,q=M[2*(NR_+1)+NR_]+T0*M[NR_];q_[(al[ia]+1)/2]+=(p*p+q*q)*(al[ia]?2:1);}
        for(int k=0;k<=(nk-1)/2;k++){double z=sqrt(q_[k])*r0;am[0]+=z;am[1]+=k*z;am[2]+=(double)k*k*z;}}
      /* time synthesis */
      double l4[3]={0},mx=0,mb=0;V S_[Q],C_[Q];for(int q=0;q<Q;q++){S_[q]=_mm512_loadu_pd(sn+(((size_t)e*Q+q)*nx+n)*Q);C_[q]=_mm512_loadu_pd(cn+(((size_t)e*Q+q)*nx+n)*Q);}
      for(int t=0;t<NT;t++){V F[3][Q],FB[Q];for(int q=0;q<Q;q++)FB[q]=S1(0.);for(int c_=0;c_<3;c_++)for(int q=0;q<Q;q++)F[c_][q]=S1(0.);
        for(int s=0;s<ns;s++){V a[2*Q];for(int q=0;q<2*Q;q++)a[q]=S1(0.);for(int ia=0;ia<na;ia++){V z=S1(TT[(size_t)al[ia]*NT+t]);const V*o=(const V*)(VV+((size_t)s*na+ia)*2*Q*Q);for(int q=0;q<2*Q;q++)a[q]=FM(z,o[q],a[q]);}
          V*f=F[s<2?s:2];for(int q=0;q<Q;q++){f[q]+=a[q]*a[q]+a[Q+q]*a[Q+q];V u=a[q]*S_[q]-a[Q+q]*C_[q];FB[q]+=u*u;}}
        for(int c_=0;c_<3;c_++)for(int q=0;q<Q;q++){V z=F[c_][q]*sf[q];l4[c_]+=_mm512_reduce_add_pd(z*z*wt[q]);}
        for(int w_=0;w_<2;w_++){double u[Q][Q];for(int q=0;q<Q;q++){V z=FB[q];if(!w_)z=(F[0][q]+F[1][q]+F[2][q])*ri[q]*ri[q];double y[Q];_mm512_storeu_pd(y,z);for(int p=0;p<Q;p++){double a=0;for(int j=0;j<Q;j++)a+=TQ[p*Q+j]*y[j];u[q][p]=a;}}
        double sm=0;for(int p=0;p<Q;p++)for(int r=0;r<Q;r++){double a=0;for(int j=0;j<Q;j++)a+=TQ[p*Q+j]*u[j][r];sm+=(p+r)?fabs(a):a;}if(w_)mb=fmax(mb,sm);else mx=fmax(mx,sm);}}
      size_t ix=(size_t)e*nx+n;for(int c_=0;c_<3;c_++){L4[ix*3+c_]=l4[c_]/NT;L4e[ix*3+c_]=e4[c_];}double z=M_PI/NT;MX[ix]=mx+eg+z*z*(am[1]*am[1]+am[0]*am[2]);MB[ix]=mb+eb;gte+=2*hr[e]*hx*egt*egt;
      if(gram){int nb=(ns+7)/8*8;(void)nb;for(int ia=0;ia<na;ia++){double kk=((al[ia]+1)/2)*Om;kk*=kk;for(int s=0;s<ns;s++){const V*a=(const V*)(VV+((size_t)s*na+ia)*2*Q*Q);V y[2*Q];for(int q=0;q<2*Q;q++)y[q]=a[q]*wt[q%Q]/tx1[q%Q];
          for(int u=0;u<=s;u++){const V*b=(const V*)(VV+((size_t)u*na+ia)*2*Q*Q);V z_=S1(0.);for(int q=0;q<2*Q;q++)z_=FM(y[q],b[q],z_);double v=_mm512_reduce_add_pd(z_);g2[s*ns+u]+=v;gt[s*ns+u]+=kk*v;}}}}
    }
  }
  #pragma omp critical
  {for(int i=0;i<ns*ns;i++){G2[i]+=g2[i];Gt[i]+=gt[i];}*Gte+=gte;}
  free(RV);free(RX);free(VV);free(mj);free(A);free(g2);free(gt);
  }
}
