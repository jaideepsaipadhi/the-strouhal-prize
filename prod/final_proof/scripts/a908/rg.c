/* 914: the residual g_k = rho_k r^2 Theta_x of the orbit at Gauss nodes, and majorants of every term.
   Coordinates rho = ln r , theta = Theta(rho,x) = a(rho) x + b(rho) sinh(gamma(rho) x).   psi_k = tensor splines + for k = 0 explicit terms:
     f(rho) sin(theta) , f = r - 3 r^-3 + 2 r^-5      (f = f' = 0 on the wall)
     ka1 P1 + ka2 P2 , P1 + P2 = Re sum_n exp(-n Z) q_n(Z - i pi/2) , Z = (rho + i theta)/2      (potential part of the far wake, harmonic functions; P1: terms n <= nlow, P2: the others)
     - H(rho) E(x) , H = ka1 P1(rho,0) + ka2 P2(rho,0) , E = 1 - x      (then the spline part vanishes on the axis)
   ka_i = erfc(-be_i ln(r/rm_i))/2.
     W_k = r^2 omega_k = -( psi_rr + A psi_rx + C psi_xx + B psi_x ) ,  A = -2 Theta_r t , C = (1+Theta_r^2) t^2 , B = -(1+Theta_r^2) t^3 Theta_xx + (2 Theta_r t Theta_rx - Theta_rr) t , t = 1/Theta_x   (index r: derivative in rho at fixed x)
     g_k = i k Om Theta_x W_k + r^-2 sum_l [ psi_l,x (W_h,r - 2 W_h) - psi_l,r W_h,x ] - nu r^-2 Theta_x [ W_rr + A W_rx + C W_xx + B W_x - 4 (W_r - Theta_r t W_x) + 4 W ]_k ,  h = k-l
   The same kernel runs in two modes: M=0 values at 8 nodes at once, M=1 majorants (every minus sign becomes a plus sign, the inputs are upper bounds of absolute values on a complex neighbourhood).
   No -ffast-math: only the order of additions is free, the error bound does not depend on it. */
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <omp.h>
#ifdef LDBL                                     /* 64-bit mantissa, one node at a time */
typedef long double real;typedef long double V;
#define NV 1
#define AT(v,s) (v)
#define UR 5.5e-20
#else
typedef double real;typedef double V __attribute__((vector_size(64)));
#define NV 8
#define AT(v,s) ((v)[s])
#define UR 1.2e-16
#endif
#ifndef KM
#define KM 17                                   /* harmonics of the orbit */
#endif
#define NXT 21
#define SUB(a,b) (M?(a)+(b):(a)-(b))
#define NEG(a) (M?(a):-(a))
static const int I4[15]={0,1,0,2,1,0,3,2,1,0,4,3,2,1,0},J4[15]={0,0,1,0,1,2,0,1,2,3,0,1,2,3,4};
static inline int id(int i,int j){int n=i+j;return n*(n+1)/2+j;}
#ifdef LDBL
static inline V set1(real a){return a;}
#else
static inline V set1(real a){return (V){a,a,a,a,a,a,a,a};}
#endif
static inline void mul4(const V*a,const V*b,V*o){for(int c=0;c<15;c++)o[c]=set1(0.);for(int p=0;p<15;p++)for(int q=0;q<15;q++)if(I4[p]+J4[p]+I4[q]+J4[q]<=4)o[id(I4[p]+I4[q],J4[p]+J4[q])]+=a[p]*b[q];}
/* second order series, coefficients of 1, e, d, e^2, e d, d^2 */
static inline void mul2(const V*a,const V*b,V*o){o[0]=a[0]*b[0];o[1]=a[0]*b[1]+a[1]*b[0];o[2]=a[0]*b[2]+a[2]*b[0];o[3]=a[0]*b[3]+a[1]*b[1]+a[3]*b[0];o[4]=a[0]*b[4]+a[1]*b[2]+a[2]*b[1]+a[4]*b[0];o[5]=a[0]*b[5]+a[2]*b[2]+a[5]*b[0];}
static inline void add2(const V*a,const V*b,V*o){for(int i=0;i<6;i++)o[i]=a[i]+b[i];}
/* series of order 2 of the derivative d_rho^i d_x^j of a series of order 4 */
static inline void der(const V*f,int i,int j,V*o){static const double F[5]={1,1,2,6,24};for(int c=0;c<6;c++){int p=I4[c],q=J4[c];o[c]=f[id(p+i,q+j)]*(F[p+i]/F[p]*F[q+j]/F[q]);}}
typedef struct {V tx,A[6],C[6],B[6],ht,th,thr;} Geo;
/* a,b,g: Taylor coefficients in rho (0..4); x; S0,H0 = sinh, cosh (g0 x); t0: 1/Theta_x (majorant mode only) */
static inline void geom(const int M,const V*a,const V*b,const V*g,V x,V S0,V H0,V t0,Geo*G)
{
  V u[15],u2[15],u3[15],u4[15],S[15],T[15];for(int c=0;c<15;c++)u[c]=set1(0.);
  for(int i=0;i<=4;i++){u[id(i,0)]=g[i]*x;if(i<4)u[id(i,1)]=g[i];}
  u[0]=set1(0.);mul4(u,u,u2);mul4(u2,u,u3);mul4(u2,u2,u4);
  for(int c=0;c<15;c++)S[c]=S0*(u2[c]*set1(.5)+u4[c]*set1((real)1/24))+H0*(u[c]+u3[c]*set1((real)1/6));
  S[0]=S[0]+S0;
  for(int c=0;c<15;c++){int i=I4[c],j=J4[c];V s=set1(0.);for(int p=0;p<=i;p++)s+=b[p]*S[id(i-p,j)];if(j==0)s+=a[i]*x;if(j==1)s+=a[i];T[c]=s;}
  V X[6],R[6],XX[6],RX[6],RR[6],t[6],v[6],v2[6],w[6],w2[6],ht[6],one[6];
  der(T,0,1,X);der(T,1,0,R);der(T,0,2,XX);der(T,1,1,RX);der(T,2,0,RR);
  if(!M)t0=set1(1.)/X[0];
  v[0]=set1(0.);for(int c=1;c<6;c++)v[c]=X[c]*t0;mul2(v,v,v2);t[0]=t0;for(int c=1;c<6;c++)t[c]=t0*SUB(v2[c],v[c]);      /* 1/(1+v) = 1 - v + v^2 */
  mul2(R,t,ht);for(int c=0;c<6;c++)G->A[c]=NEG(ht[c]*set1(2.));
  mul2(R,R,one);one[0]=one[0]+set1(1.);mul2(t,t,w);mul2(one,w,G->C);
  mul2(G->C,t,w);mul2(w,XX,w2);mul2(ht,RX,w);for(int c=0;c<6;c++)w[c]=SUB(w[c]*set1(2.),RR[c]);V w3[6];mul2(w,t,w3);for(int c=0;c<6;c++)G->B[c]=SUB(w3[c],w2[c]);
  G->tx=X[0];G->ht=ht[0];G->th=T[0];G->thr=R[0];
}
/* psi: Taylor coefficients (15) in (rho,x);  out: W, W_r-2W, W_x, viscous term N = nu r^-2 Theta_x [...] */
static inline void vort(const int M,const V*P,const Geo*G,V nr,V*W0,V*Wr2,V*Wx,V*Vs)
{
  V rr[6],rx[6],xx[6],x1[6],a[6],b[6],c_[6],W[6];der(P,2,0,rr);der(P,1,1,rx);der(P,0,2,xx);der(P,0,1,x1);
  mul2(G->A,rx,a);mul2(G->C,xx,b);mul2(G->B,x1,c_);for(int c=0;c<6;c++)W[c]=NEG(rr[c]+a[c]+b[c]+c_[c]);
  V two=set1(2.),four=set1(4.);*W0=W[0];*Wr2=SUB(W[1],two*W[0]);*Wx=W[2];
  *Vs=nr*G->tx*(SUB(two*W[3]+G->A[0]*W[4]+G->C[0]*two*W[5]+G->B[0]*W[2]+four*W[0],four*SUB(W[1],G->ht*W[2])));
}
/* one group of harmonics */
typedef struct {int nc,*comp;int*i0;int NR,NX;const double*c[15];const double*BR[5];const double*XR[5];} Grp;                /* comp: real component index (0; 2k-1, 2k); i0[e]: first spline on cell e or -1; c[(a,b)]: (nc, NR-a, NX-b); BR[a]: (NE,m,12-a), XR[a]: (NE,12,12-a) */
/* P12 = degree+1 */
#define P1 12
#ifndef LDBL
#include <immintrin.h>
/* transposed tables of the angular basis functions (inner loops over the nodes, padded to 16) */
typedef struct {real*bt[5];double*xt[5];} GT;
static GT*tables_(int m,int nxi,int ng,const void**gd)
{
  GT*T=malloc(sizeof(GT)*(ng>0?ng:1));
  for(int g=0;g<ng;g++)for(int b=0;b<5;b++){int nbb=P1-b;const real*C=(const real*)gd[53*g+27+b];const double*X=(const double*)gd[53*g+32+b];real*t=aligned_alloc(64,sizeof(real)*(size_t)nxi*nbb*16);double*x=aligned_alloc(64,sizeof(double)*(size_t)nxi*nbb*16);memset(t,0,sizeof(real)*(size_t)nxi*nbb*16);memset(x,0,sizeof(double)*(size_t)nxi*nbb*16);
    for(int n=0;n<nxi;n++)for(int j=0;j<nbb;j++){for(int s=0;s<m;s++)t[((size_t)n*nbb+j)*16+s]=C[((size_t)n*m+s)*nbb+j];for(int q=0;q<P1;q++)x[((size_t)n*nbb+j)*16+q]=X[((size_t)n*P1+q)*nbb+j];}
    T[g].bt[b]=t;T[g].xt[b]=x;}
  return T;
}
static void tfree(GT*T,int ng){for(int g=0;g<ng;g++)for(int b=0;b<5;b++){free(T[g].bt[b]);free(T[g].xt[b]);}free(T);}
#endif
void rgblock(int m,int nxi,int NE,int ng,const long*gi,const void**gd,
  const real*xg,const real*RT,const real*XT,const real*RH,const real*S2,const real*C2,const real*ET,const real*PQ,const double*MX,const double*MP,const double*ME,const real*EA,const real*EL,const real*SA,const real*CA,double nu_,double Om_,
  int nk,const int*ko,double*gre,double*gim,double*er,
  int nrho,const double*rhoV,const double*MR,const double*MA,double Nu_,
  const double*Rend,const double*rl,double*out,double*fer,double*fei,const int*fcell,const double*gw,int KO,const real*LW,double*ax,int nlow,double*axe,double Lam,int NG,int flags)
/* flags: 1 = without the explicit part of harmonic 0 , 2 = viscous term only (call with Om = 0) */
/* NG: number of cells for which gre, gim are stored */
/* axe: (nk,NE,2) bound of the error of ax, as polynomials in rho ; Lam: Lebesgue constant of the nodes */
/* LW: (2,m) weights of the values at the left and right end of a cell ; ax: (nk,NE*m,4) data on the axis (theta = 0: re, im ; theta = pi: re, im):  - nu omega_k for even k ,  -(nu d_theta omega + sum_{l even} omega_l d_rho psi_{k-l})_k for odd k */
/* RH: (NE,m) rho/2 ; XT: (NE,m,NXT): f, f', w, w', v (W = w sin, bracket v sin), ka1..ka1'''' , ka2..ka2'''' , H_0..H_4 (Taylor), exp(-rho/2) ; S2, C2: sin, cos of Theta/2 at the knots x_a ; ET: (nxi*m,5) Taylor coefficients of E ; PQ: (4,9,6,2) coefficients of q_n and of the derivatives d/dZ (degree <= 5)
   MX: (NE,2,nrho,NXT) majorants of XT ; MP: (NE,nxi,2,nrho,2,3) bounds of |P_i|, |F_i'|, |F_i''| ; ME: (nxi,2,nrho,5) of E */
/* gi: per group 4 integers nc,NR,NX,0 ; pointers packed in gd: comp(int*), i0(int*), c[15], BR[5], XR[5], BX[5], XX[5], jx(int*), ce[15]
   ce[(a,b)]: (nc, NR-a) bound of the rounding errors of the coefficients c[(a,b)] (largest over the angular index), in units of the unit roundoff
   The angular cells may be finer than those of a group: jx[n] = first spline of the group on cell n ; BX[b]: (nxi,m,12-b) , XX[b]: (nxi,12,12-b) ; xg: nodes x (nxi*m)
   RT: (NE,m,17): r^-2, r, a0..a4, b0..b4, g0..g4  ; EA: (NE,m,nxi) exp(g0 x_a) ; EL: (NE,m,m) exp(g0 (x-x_a)) ; SA, CA: sin, cos of Theta at the knots x_a
   gre, gim: (nk, NG*m, nxi*m) ; er: (nk,NE,nxi): bound of the root mean square of g - interpolant (nodes with rounding errors)
   MR: majorants per radial cell (NE, 2 modes, nrho, 17) ; MA: per cell (NE,nxi,2,nrho,5): sup cosh , sup |1/Theta_x| , sup |sin|,|cos| , |x| ; 
   out: (2*KM+1,NE,nxi): bound of int |f_k|^2 dA , f_k = sum u_l om_{k-l} for r > Rend[k] ; fcell[i]: cell in which the nodal values of r^2 f_{k,r} Theta_x are stored (first cell outside), or -1 */
{
  const int M2=nxi*m,NC=2*KM+1;const real nu=(real)4/100,Om=Om_;(void)nu_;
#ifndef LDBL
  GT*T=tables_(m,nxi,ng,gd);double WP[8][16] __attribute__((aligned(64)));for(int ir=0;ir<nrho;ir++){double w=1;for(int p=0;p<16;p++,w*=rhoV[ir])WP[ir][p]=p<P1?.5*(w+1/w):0;}
#endif
  #pragma omp parallel
  {
  size_t nb=(size_t)NC*4*m*M2;V*F=aligned_alloc(64,nb*sizeof(real));                                          /* psi_x, psi_r, W_r-2W, W_x of every component at the nodes */
  V*W=aligned_alloc(64,(size_t)NC*m*M2*sizeof(real)),*VS=aligned_alloc(64,(size_t)NC*m*M2*sizeof(real));Geo*GG=aligned_alloc(64,sizeof(Geo)*(size_t)m*M2/NV);
  real*tmp=aligned_alloc(64,sizeof(real)*15*(size_t)m*M2),*rv=malloc(sizeof(real)*m*128);
  double*mj=malloc(sizeof(double)*(size_t)NC*15*nxi*2*nrho);char act[64];
  #pragma omp for schedule(dynamic,1)
  for(int e=0;e<NE;e++)
  {
    memset(act,0,64);const real*rt=RT+(size_t)e*m*17;
    /* geometry */
    for(int q=0;q<m;q++){const real*R=rt+17*q;V a[5],b[5],g[5];for(int i=0;i<5;i++){a[i]=set1(R[2+i]);b[i]=set1(R[7+i]);g[i]=set1(R[12+i]);}
      for(int z=0;z<M2/NV;z++){V x,S0,H0;for(int s=0;s<NV;s++){int j=z*NV+s,n=j/m;real E=EA[((size_t)e*m+q)*nxi+n]*EL[((size_t)e*m+q)*m+j%m],Ei=1/E;AT(x,s)=xg[j];AT(S0,s)=(E-Ei)/2;AT(H0,s)=(E+Ei)/2;}
        geom(0,a,b,g,x,S0,H0,set1(0.),GG+(size_t)q*(M2/NV)+z);}}
    /* fields of the splines */
    for(int ig=0;ig<ng;ig++)
    {
      const long*G=gi+4*ig;int nc=G[0],NX=G[2];const void**D=gd+53*ig;const int*jx=(const int*)D[37];const int*comp=(const int*)D[0],*i0=(const int*)D[1];int i00=i0[e];if(i00<0)continue;
      for(int ic=0;ic<nc;ic++)
      {
        int cc=comp[ic];if(!act[cc]){act[cc]=1;memset(F+((size_t)cc*4*m*M2)/NV,0,sizeof(real)*4*m*M2);memset(W+(size_t)cc*m*M2/NV,0,sizeof(real)*m*M2);memset(VS+(size_t)cc*m*M2/NV,0,sizeof(real)*m*M2);memset(mj+(size_t)cc*15*nxi*2*nrho,0,sizeof(double)*15*nxi*2*nrho);}      /* several files may carry the same harmonic: their fields are added */
        for(int a=0;a<=4;a++)for(int b=0;b<=4-a;b++)
        {
          int f=id(a,b),na=P1-a,nbb=P1-b,NXb=NX-b,NRa=G[1]-a;const real*c=(const real*)D[2+f]+(size_t)ic*NRa*NXb+(size_t)i00*NXb,*BR=(const real*)D[17+a]+(size_t)e*m*na;const double*XR=(const double*)D[22+a]+(size_t)e*P1*na;
          real fac=1;for(int i=2;i<=a;i++)fac/=i;for(int i=2;i<=b;i++)fac/=i;                                  /* Taylor coefficients */
          if(f){
          for(int q=0;q<m;q++){real*r=rv+q*128;for(int j=0;j<NXb;j++)r[j]=0;for(int i=0;i<na;i++){real w=BR[q*na+i];const real*ci=c+(size_t)i*NXb;for(int j=0;j<NXb;j++)r[j]+=w*ci[j];}}
          for(int q=0;q<m;q++){real*o=tmp+((size_t)f*m+q)*M2,*r=rv+q*128;
#ifdef LDBL
          for(int n=0;n<nxi;n++){const real*C=(const real*)D[27+b]+(size_t)n*m*nbb,*rn=r+jx[n];for(int s=0;s<m;s++){real v=0;for(int j=0;j<nbb;j++)v+=C[s*nbb+j]*rn[j];o[n*m+s]=v*fac;}}}
#else
          for(int n=0;n<nxi;n++){const real*C=T[ig].bt[b]+(size_t)n*nbb*16,*rn=r+jx[n];V a0=set1(0.),a1=a0;const V*c_=(const V*)C;for(int j=0;j<nbb;j++){V w=set1(rn[j]);a0+=c_[2*j]*w;a1+=c_[2*j+1]*w;}a0*=set1(fac);a1*=set1(fac);if(m>=8){_mm512_storeu_pd(o+n*m,(__m512d)a0);_mm512_mask_storeu_pd(o+n*m+8,(__mmask8)((1u<<(m-8))-1),(__m512d)a1);}else _mm512_mask_storeu_pd(o+n*m,(__mmask8)((1u<<m)-1),(__m512d)a0);}}
#endif

          /* majorants from the Chebyshev coefficients on the cell */
          double t1[P1][128];memset(t1,0,sizeof t1);for(int p=0;p<P1;p++)for(int i=0;i<na;i++){double w=XR[p*na+i];const real*ci=c+(size_t)i*NXb;for(int j=0;j<NXb;j++)t1[p][j]+=w*(double)ci[j];}
#ifdef LDBL
          for(int n=0;n<nxi;n++)
          {
            const double*X=(const double*)D[32+b]+(size_t)n*P1*nbb;const int n_=jx[n];double cp[P1]={0},cq[P1]={0},mx=0,me=0;const double*ce=(const double*)D[38+f]+(size_t)ic*NRa+i00;for(int i=0;i<na;i++)me=fmax(me,ce[i]);
            for(int i=0;i<na;i++)for(int j=0;j<nbb;j++)mx=fmax(mx,fabs((double)c[(size_t)i*NXb+n_+j]));
            for(int p=0;p<P1-a;p++)for(int q=0;q<nbb;q++){double v=0;for(int j=0;j<nbb;j++)v+=X[q*nbb+j]*t1[p][n_+j];v=fabs(v)+1e-14*mx+2*me*UR;cp[p]+=v;cq[q]+=v;}
            for(int ir=0;ir<nrho;ir++){double R=rhoV[ir],s1=0,s2=0,w=1,mr=ir?mx:mx+me;                 /* the bound of the rounding errors uses the first R only */
             for(int p=0;p<P1;p++,w*=R){double w_=.5*(w+1/w);s1+=cp[p]*w_;s2+=cq[p]*w_;}
              mj[((((size_t)cc*15+f)*nxi+n)*2+0)*nrho+ir]+=fac*fmax(s1,mr);mj[((((size_t)cc*15+f)*nxi+n)*2+1)*nrho+ir]+=fac*fmax(s2,mr);}
          }}
#else
        const int q_=f;double mc[128];for(int j=0;j<NXb;j++){mc[j]=0;for(int i=0;i<na;i++)mc[j]=fmax(mc[j],fabs((double)c[(size_t)i*NXb+j]));}
        const double*ce=(const double*)D[38+q_]+(size_t)ic*NRa+i00;double me=0;for(int i=0;i<na;i++)me=fmax(me,ce[i]);
        for(int n=0;n<nxi;n++)
        {
          const double*X=T[ig].xt[b]+(size_t)n*nbb*16;const int n_=jx[n];double cp[16] __attribute__((aligned(64)))={0},mx=0;V q0=set1(0.),q1=q0;for(int j=0;j<nbb;j++)mx=mc[n_+j]>mx?mc[n_+j]:mx;const V ad=set1(1e-14*mx+2*me*UR);const V m1b=set1(1.),m2=(V)_mm512_maskz_mov_pd((__mmask8)((1u<<(nbb-8))-1),_mm512_set1_pd(1.));
          for(int p=0;p<P1-a;p++){V a0=set1(0.),a1=a0;const V*x_=(const V*)X;const double*t_=t1[p]+n_;for(int j=0;j<nbb;j++){V w=set1(t_[j]);a0+=x_[2*j]*w;a1+=x_[2*j+1]*w;}a0=((V)_mm512_abs_pd((__m512d)a0)+ad)*m1b;a1=((V)_mm512_abs_pd((__m512d)a1)+ad)*m2;q0+=a0;q1+=a1;cp[p]=_mm512_reduce_add_pd((__m512d)(a0+a1));}
          for(int ir=0;ir<nrho;ir++){const V*wp=(const V*)WP[ir];double s1=_mm512_reduce_add_pd((__m512d)(((V*)cp)[0]*wp[0]+((V*)cp)[1]*wp[1])),s2=_mm512_reduce_add_pd((__m512d)(q0*wp[0]+q1*wp[1])),mr=ir?mx:mx+me;
            mj[((((size_t)cc*15+q_)*nxi+n)*2+0)*nrho+ir]+=fac*fmax(s1,mr);mj[((((size_t)cc*15+q_)*nxi+n)*2+1)*nrho+ir]+=fac*fmax(s2,mr);}
        }}
#endif

        }
        for(int q=0;q<m;q++){V nr=set1(nu*rt[17*q]);for(int z=0;z<M2/NV;z++){V P[15];P[0]=set1(0.);for(int f=1;f<15;f++)P[f]=((V*)(tmp+((size_t)f*m+q)*M2))[z];size_t k=(size_t)q*(M2/NV)+z;V*o=F+((size_t)cc*4*m*M2)/NV+4*k;
          V w,wr,wx,vs;vort(0,P,GG+k,nr,&w,&wr,&wx,&vs);o[0]+=P[id(0,1)];o[1]+=P[id(1,0)];W[(size_t)cc*m*M2/NV+k]+=w;o[2]+=wr;o[3]+=wx;VS[(size_t)cc*m*M2/NV+k]+=vs;}}
      }
    }
    /* explicit part of harmonic 0 */
    if(!act[0]){act[0]=1;memset(F,0,sizeof(real)*4*m*M2);memset(W,0,sizeof(real)*m*M2);memset(VS,0,sizeof(real)*m*M2);for(int i=0;i<15*nxi*2*nrho;i++)mj[i]=0;}
    const int prod=!(flags&2);const int far=(flags&1)?0:XT[((size_t)e*m+m-1)*NXT+5]>0||XT[((size_t)e*m+m-1)*NXT+10]>0;
    if(!(flags&1))for(int q=0;q<m;q++){const real*Xt=XT+((size_t)e*m+q)*NXT,*R=rt+17*q;real r2=rt[17*q];for(int n=0;n<nxi;n++){size_t ia=((size_t)e*m+q)*nxi+n;real s0=SA[ia],c0=CA[ia],s2=S2[ia],c2=C2[ia];
      real xa=(real)n/nxi,E0=EA[ia],Sa=(E0-1/E0)/2,tha=R[2]*xa+R[7]*Sa;                       /* Theta at the knot x_a */
      for(int s=0;s<m;s++){int j=n*m+s;size_t k=(size_t)q*(M2/NV)+j/NV;int l=j%NV;(void)l;const Geo*g=GG+k;real E=E0*EL[((size_t)e*m+q)*m+s],d=R[2]*(xg[j]-xa)+R[7]*((E-1/E)/2-Sa),d2=d*d,sd=0,cd=0;for(int i=14;i>=1;i--){sd=(1-sd)*d2/((2*i)*(2*i+1));cd=(1-cd)*d2/((2*i-1)*(2*i));}
        sd=d*(1-sd);cd=1-cd;real si=s0*cd+c0*sd,co=c0*cd-s0*sd,tx=AT(g->tx,l),tr=AT(g->thr,l);V*o=F+4*k;                                    /* sin(theta), cos(theta) */
        AT(o[0],l)+=Xt[0]*co*tx;AT(o[1],l)+=Xt[1]*si+Xt[0]*co*tr;AT(W[k],l)+=Xt[2]*si;AT(o[2],l)+=(Xt[3]-2*Xt[2])*si+Xt[2]*co*tr;AT(o[3],l)+=Xt[2]*co*tx;AT(VS[k],l)+=nu*Xt[4]*si*tx*r2;
        if(far){
          real h=d/2,h2=h*h,sh=0,ch=0;for(int i=12;i>=1;i--){sh=(1-sh)*h2/((2*i)*(2*i+1));ch=(1-ch)*h2/((2*i-1)*(2*i));}sh=h*(1-sh);ch=1-ch;
          real er=Xt[NXT-1]*(c2*ch-s2*sh),ei=-Xt[NXT-1]*(s2*ch+c2*sh);                               /* exp(-Z) */
          real lr=RH[(size_t)e*m+q],li=(tha+d)/2-1.5707963267948966192313216916397514L;
          real P[2][3][2]={{{0}}},pr=1,pi=0;
          for(int n_=0;n_<9;n_++){int pt=n_>nlow;for(int i=0;i<3;i++){const real*c=PQ+(i*9+n_)*12;real a_=c[10],b_=c[11];for(int z=4;z>=0;z--){real t_=a_*lr-b_*li+c[2*z];b_=a_*li+b_*lr+c[2*z+1];a_=t_;}P[pt][i][0]+=pr*a_-pi*b_;P[pt][i][1]+=pr*b_+pi*a_;}real t_=pr*er-pi*ei;pi=pr*ei+pi*er;pr=t_;}
          for(int pt=0;pt<2;pt++){const real*k_=Xt+5+5*pt;if(k_[0]==0)continue;
          real p0=P[pt][0][0],p_r=P[pt][1][0]/2,p_t=-P[pt][1][1]/2,prr=P[pt][2][0]/4,prt=-P[pt][2][1]/4,w=-(k_[2]*p0+2*k_[1]*p_r),wr=-(k_[3]*p0+3*k_[2]*p_r+2*k_[1]*prr),wt=-(k_[2]*p_t+2*k_[1]*prt),br=-(k_[4]*p0+4*k_[3]*p_r+4*k_[2]*prr)-4*wr+4*w;
          real yt=k_[0]*p_t,yr=k_[1]*p0+k_[0]*p_r;AT(o[0],l)+=yt*tx;AT(o[1],l)+=yr+yt*tr;AT(W[k],l)+=w;AT(o[2],l)+=wr+wt*tr-2*w;AT(o[3],l)+=wt*tx;AT(VS[k],l)+=nu*r2*tx*br;}
        }}}}
    if(far)for(int q=0;q<m;q++){const real*H_=XT+((size_t)e*m+q)*NXT+15;V nr=set1(nu*rt[17*q]);for(int z=0;z<M2/NV;z++){V P[15];for(int f=0;f<15;f++){for(int l=0;l<NV;l++)AT(P[f],l)=-H_[I4[f]]*ET[(z*NV+l)*5+J4[f]];}
      size_t k=(size_t)q*(M2/NV)+z;V w,wr,wx,vs;vort(0,P,GG+k,nr,&w,&wr,&wx,&vs);V*o=F+4*k;o[0]+=P[id(0,1)];o[1]+=P[id(1,0)];W[k]+=w;o[2]+=wr;o[3]+=wx;VS[k]+=vs;}}
    /* products */
    int La=0;for(int k=0;k<=KM;k++)if(act[k?2*k-1:0])La=k;double r_=rl[e];
    for(int i=0;i<nk;i++)
    {
      int k=ko[i];if(r_>=Rend[k]*(1-1e-12)&&k>0){if(e<NG)for(int q=0;q<m;q++){memset(gre+(((size_t)i*NG+e)*m+q)*M2,0,sizeof(double)*M2);if(gim)memset(gim+(((size_t)i*NG+e)*m+q)*M2,0,sizeof(double)*M2);}continue;}
      #define CP(A,l,ix,re,im) {if(l==0){re=(A)[ix];im=set1(0.);}else{int L_=l>0?l:-l;re=(A)[(size_t)(2*L_-1)*ST+ix]*rh;im=(A)[(size_t)(2*L_)*ST+ix]*rh;if(l>0)im=-im;}}
      V rh=set1(sqrtl(.5L));const size_t ST=(size_t)4*m*M2/NV,SW=(size_t)m*M2/NV;
      for(size_t z=0;z<(size_t)m*M2/NV;z++)
      {
        V sr=set1(0.),si=set1(0.);
        if(prod)for(int l=-La;l<=La;l++){int h=k-l;if(h>La||h<-La)continue;V ar,ai,br,bi,cr,ci,dr,di;CP(F,l,4*z,ar,ai);CP(F,h,4*z+2,br,bi);CP(F,l,4*z+1,cr,ci);CP(F,h,4*z+3,dr,di);sr+=ar*br-ai*bi-cr*dr+ci*di;si+=ar*bi+ai*br-cr*di-ci*dr;}
        int q=z/(M2/NV);real r2=rt[17*q];sr*=set1(r2);si*=set1(r2);
        if(k<=La){V wr,wi,vr,vi;if(k==0){wr=W[z];wi=set1(0.);vr=VS[z];vi=set1(0.);}else{wr=W[(2*k-1)*SW+z]*rh;wi=-W[2*k*SW+z]*rh;vr=VS[(2*k-1)*SW+z]*rh;vi=-VS[2*k*SW+z]*rh;}
          V o=GG[z].tx*set1(k*Om);sr+=-o*wi-vr;si+=o*wr-vi;}
        for(int s=0;s<NV;s++){size_t j=(((size_t)i*NG+e)*m)*M2+z*NV+s;gre[j]=AT(sr,s);if(gim)gim[j]=AT(si,s);}
      }
    }
    /* data on the axis, from the interpolants of the first and the last cell */
    for(int q=0;q<m;q++)for(int sd=0;sd<2;sd++)
    {
      real wl[KM+1][2],wx[KM+1][2],pr[KM+1][2],r2=rt[17*q],tx=0;memset(wl,0,sizeof wl);memset(wx,0,sizeof wx);memset(pr,0,sizeof pr);const size_t ST=(size_t)4*m*M2,SW=(size_t)m*M2;const real*F_=(real*)F,*W_=(real*)W;
      for(int s=0;s<m;s++){real w=LW[sd*m+s];size_t j=(sd?(size_t)(nxi-1)*m:0)+s,z=(size_t)q*(M2/NV)+j/NV,p=j%NV,zz=z*4*NV+p,zw=z*NV+p;tx+=w*AT(GG[z].tx,p);
        for(int k=0;k<=La;k++)for(int c=0;c<(k?2:1);c++){int cc=k?2*k-1+c:0;real f=k?(c?-1:1)*sqrtl(.5L):1;wl[k][c]+=f*w*W_[(size_t)cc*SW+zw];pr[k][c]+=f*w*F_[(size_t)cc*ST+zz+NV];wx[k][c]+=f*w*F_[(size_t)cc*ST+zz+3*NV];}}
      for(int i=0;i<nk;i++){int k=ko[i];double*o=ax+(((size_t)i*NE+e)*m+q)*4+2*sd;o[0]=o[1]=0;if((r_>=Rend[k]*(1-1e-12)&&k>0))continue;
        if(k%2==0){if(k<=La){o[0]=-nu*r2*wl[k][0];o[1]=-nu*r2*wl[k][1];}}
        else{real a_=0,b_=0;if(k<=La){a_=nu*wx[k][0]/tx;b_=nu*wx[k][1]/tx;}if(prod)for(int l=-La;l<=La;l++){int h=k-l;if(l%2||h>La||h<-La)continue;int L=abs(l),H=abs(h);real wr=wl[L][0],wi=l<0?-wl[L][1]:wl[L][1],qr=pr[H][0],qi=h<0?-pr[H][1]:pr[H][1];a_+=wr*qr-wi*qi;b_+=wr*qi+wi*qr;}o[0]=-r2*a_;o[1]=-r2*b_;}}
    }
    /* majorants, truncation error and rounding error */
    double wsum=0;(void)wsum;
    for(int n=0;n<nxi;n++)
    {
      double best[2][NC+KM+1][2];for(int a=0;a<2;a++)for(int b=0;b<NC+KM+1;b++){best[a][b][0]=best[a][b][1]=1e300;}double axb[2][KM+1][2],axg[KM+1];const int edge=n==0||n==nxi-1;for(int b=0;b<=KM;b++){axb[0][b][0]=axb[1][b][0]=axg[b]=1e300;}double G1[NC+KM+1],F1[NC+KM+1];for(int b=0;b<NC+KM+1;b++)G1[b]=F1[b]=1e300;
      for(int md=0;md<2;md++)for(int ir=0;ir<nrho;ir++)
      {
        const double*R=MR+(((size_t)e*2+md)*nrho+ir)*17,*A=MA+((((size_t)e*nxi+n)*2+md)*nrho+ir)*5;V a[5],b[5],g[5];for(int i=0;i<5;i++){a[i]=set1(R[2+i]);b[i]=set1(R[7+i]);g[i]=set1(R[12+i]);}
        Geo gg;geom(1,a,b,g,set1(A[4]),set1(A[0]),set1(A[0]),set1(A[1]),&gg);double f0[4][KM+1],w0[KM+1],v0[KM+1];memset(f0,0,sizeof f0);memset(w0,0,sizeof w0);memset(v0,0,sizeof v0);
        for(int cc=0;cc<NC;cc++){if(!act[cc])continue;int k=(cc+1)/2;real s=cc?sqrtl(.5L):1;V P[15];P[0]=set1(0.);for(int f=1;f<15;f++)P[f]=set1(mj[((((size_t)cc*15+f)*nxi+n)*2+md)*nrho+ir]*s);V w,wr,wx,vs;vort(1,P,&gg,set1(nu*R[0]),&w,&wr,&wx,&vs);
          f0[0][k]+=AT(P[id(0,1)],0);f0[1][k]+=AT(P[id(1,0)],0);f0[2][k]+=AT(wr,0);f0[3][k]+=AT(wx,0);w0[k]+=AT(w,0);v0[k]+=AT(vs,0);}
        {const double*Mx=MX+(((size_t)e*2+md)*nrho+ir)*NXT,*Mq=MP+((((size_t)e*nxi+n)*2+md)*nrho+ir)*6,*Me=ME+(((size_t)n*2+md)*nrho+ir)*5;double sc=A[2],tx=AT(gg.tx,0),tr=AT(gg.thr,0),r2=R[0];
        if(!(flags&1)){f0[0][0]+=Mx[0]*sc*tx;f0[1][0]+=Mx[1]*sc+Mx[0]*sc*tr;w0[0]+=Mx[2]*sc;f0[2][0]+=(Mx[3]+2*Mx[2])*sc+Mx[2]*sc*tr;f0[3][0]+=Mx[2]*sc*tx;v0[0]+=nu*Mx[4]*sc*tx*r2;}
        if(far){for(int pt=0;pt<2;pt++){const double*k_=Mx+5+5*pt,*Mp=Mq+3*pt;if(k_[0]==0)continue;double p0=Mp[0],p1=Mp[1]/2,p2=Mp[2]/4,w=k_[2]*p0+2*k_[1]*p1,wr=k_[3]*p0+3*k_[2]*p1+2*k_[1]*p2,wt=k_[2]*p1+2*k_[1]*p2,br=k_[4]*p0+4*k_[3]*p1+4*k_[2]*p2+4*wr+4*w,yt=k_[0]*p1,yr=k_[1]*p0+k_[0]*p1;f0[0][0]+=yt*tx;f0[1][0]+=yr+yt*tr;w0[0]+=w;f0[2][0]+=wr+wt*tr+2*w;f0[3][0]+=wt*tx;v0[0]+=nu*r2*tx*br;}
          V P[15];for(int f=0;f<15;f++)P[f]=set1(Mx[15+I4[f]]*Me[J4[f]]);V w_,wr_,wx_,vs_;vort(1,P,&gg,set1(nu*r2),&w_,&wr_,&wx_,&vs_);f0[0][0]+=AT(P[id(0,1)],0);f0[1][0]+=AT(P[id(1,0)],0);f0[2][0]+=AT(wr_,0);f0[3][0]+=AT(wx_,0);w0[0]+=AT(w_,0);v0[0]+=AT(vs_,0);}}
        double rr=rhoV[ir],tm=2*pow(rr,-(m-1))/(rr-1);
        for(int i=0;i<nk;i++){int k=ko[i];double s=0;if(prod)for(int l=-La;l<=La;l++){int h=abs(k-l),L=abs(l);if(h>La)continue;s+=f0[0][L]*f0[2][h]+f0[1][L]*f0[3][h];}s*=R[0];if(k<=La)s+=k*Om*AT(gg.tx,0)*w0[k]+v0[k];if(s*tm<best[md][i][0])best[md][i][0]=s*tm;if(ir==0&&s<G1[i])G1[i]=s;}
        if(edge)for(int i=0;i<nk;i++){int k=ko[i];if(k>KM)continue;double s=0;if(k%2==0){if(k<=La)s=nu*w0[k];}else{if(k<=La)s=nu*A[1]*f0[3][k];if(prod)for(int l=-La;l<=La;l++){int h=abs(k-l),L=abs(l);if(l%2||h>La)continue;s+=w0[L]*f0[1][h];}}s*=R[0];if(s*tm<axb[md][i][0])axb[md][i][0]=s*tm;if(ir==0&&s<axg[i])axg[i]=s;}
        /* f_k r = sum ( t psi_x , psi_r - Theta_r t psi_x )_l W_h / r^2 */
        double T0=A[1],ht=AT(gg.ht,0);
        for(int k=1;k<=2*La&&k<=KO;k++){double s=0;for(int l=-La;l<=La;l++){int h=abs(k-l),L=abs(l);if(h>La)continue;s+=(T0*f0[0][L]+f0[1][L]+ht*f0[0][L])*w0[h];}s*=R[0];if(s*tm<best[md][k][1])best[md][k][1]=s*tm;if(ir==0&&s<F1[k])F1[k]=s;}
      }
      for(int i=0;i<nk;i++){int k=ko[i];er[((size_t)i*NE+e)*nxi+n]=(r_>=Rend[k]*(1-1e-12)&&k>0)?0.:2*(best[0][i][0]+best[1][i][0])+Nu_*UR*G1[i];}
      if(edge)for(int i=0;i<nk;i++){int k=ko[i];axe[((size_t)i*NE+e)*2+(n>0)]=(k>KM||(r_>=Rend[k]*(1-1e-12)&&k>0))?0.:(1+Lam)*axb[0][i][0]+Lam*(1+Lam)*axb[1][i][0]+Lam*Lam*Nu_*UR*axg[i];}
      /* outside the splines: int |f_k|^2 dA over the cell */
      for(int k=1;k<=KO;k++)
      {
        double*o=out+((size_t)k*NE+e)*nxi+n;*o=0;if(r_<(k<=KM?Rend[k]:1.)*(1-1e-12)||k>2*La)continue;
        double S=0;int fc=-1;for(int i=0;i<nk;i++)if(ko[i]==k&&fcell[i]==e)fc=i;
        for(int q=0;q<m;q++)for(int s=0;s<m;s++)
        {
          size_t j=(size_t)n*m+s,z=(size_t)q*(M2/NV)+j/NV;int p=j%NV;double ar=0,ai=0,br=0,bi=0,t=1/AT(GG[z].tx,p),h_=AT(GG[z].ht,p);(void)p;const size_t ST=(size_t)4*m*M2,SW=(size_t)m*M2;const real*F_=(real*)F,*W_=(real*)W;size_t zz=z*4*NV+p,zw=z*NV+p;
          #define CQ(A,l,st,ix,re,im) {if(l==0){re=(A)[ix];im=0;}else{int L_=l>0?l:-l;re=(A)[(size_t)(2*L_-1)*(st)+ix]*0.70710678118654752;im=(A)[(size_t)(2*L_)*(st)+ix]*0.70710678118654752;if(l>0)im=-im;}}
          for(int l=-La;l<=La;l++){int h=k-l;if(h>La||h<-La)continue;double pr,pi_,qr,qi,wr,wi;CQ(F_,l,ST,zz,pr,pi_);CQ(F_,l,ST,zz+NV,qr,qi);CQ(W_,h,SW,zw,wr,wi);double ur=t*pr,ui=t*pi_,vr=qr-h_*pr,vi=qi-h_*pi_;ar+=ur*wr-ui*wi;ai+=ur*wi+ui*wr;br+=vr*wr-vi*wi;bi+=vr*wi+vi*wr;}
          double r2=rt[17*q];ar*=r2;ai*=r2;br*=r2;bi*=r2;S+=gw[q]*gw[s]*(ar*ar+ai*ai+br*br+bi*bi);if(fc>=0){fer[((size_t)fc*m+q)*M2+j]=ar*AT(GG[z].tx,p);fei[((size_t)fc*m+q)*M2+j]=ai*AT(GG[z].tx,p);}   /* r f_{k,r} Theta_x */
        }
        /* |f|^2 dA = |r f|^2 Theta_x drho dx ; gw sums to 2 : mean value = S/4 */
        double mean=sqrt(S/4)+2*(best[0][k][1]+best[1][k][1])+Nu_*UR*F1[k];*o=mean*mean;
      }
    }
  }
  free(F);free(W);free(VS);free(GG);free(tmp);free(rv);free(mj);
  }
#ifndef LDBL
  tfree(T,ng);
#endif
}
