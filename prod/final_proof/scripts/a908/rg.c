/* 914: the residual g_k = rho_k r^2 Theta_x of the orbit at Gauss nodes, and majorants of every term.
   Coordinates rho = ln r , theta = Theta(rho,x) = a(rho) x + b(rho) sinh(gamma(rho) x).   psi_k = tensor splines + (k=0) base f(r) sin(theta), f = r - 3 r^-3 + 2 r^-5 (f = f' = 0 at r = 1).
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
void rgblock(int m,int nxi,int NE,int ng,const long*gi,const void**gd,const real**BX,const double**XX,
  const real*xg,const real*RT,const real*EA,const real*EL,const real*SA,const real*CA,double nu_,double Om_,
  int nk,const int*ko,double*gre,double*gim,double*er,
  int nrho,const double*rhoV,const double*MR,const double*MA,double Nu_,
  const double*Rend,const double*rl,double*out,double*fer,double*fei,const int*fcell,const double*gw,int KO)
/* gi: per group 4 integers nc,NR,NX,(offset unused) followed by pointers packed in gd: comp(int*), i0(int*), c[15], BR[5], XR[5]
   BX[b]: (nxi,m,12-b) , XX[b]: (nxi,12,12-b) ; xg: nodes x (nxi*m)
   RT: (NE,m,17): r^-2, r, a0..a4, b0..b4, g0..g4  ; EA: (NE,m,nxi) exp(g0 x_a) ; EL: (NE,m,m) exp(g0 (x-x_a)) ; SA, CA: sin, cos of Theta at the knots x_a
   gre, gim: (nk, NE*m, nxi*m) ; er: (nk,NE,nxi): bound of the root mean square of g - interpolant (nodes with rounding errors)
   MR: majorants per radial cell (NE, 2 modes, nrho, 17) ; MA: per cell (NE,nxi,2,nrho,5): sup cosh , sup |1/Theta_x| , sup |sin|,|cos| , |x| ; 
   out: (2*KM+1,NE,nxi): bound of int |f_k|^2 dA , f_k = sum u_l om_{k-l} for r > Rend[k] ; fcell[i]: cell in which the nodal values of r^2 f_{k,r} Theta_x are stored (first cell outside), or -1 */
{
  const int M2=nxi*m,NC=2*KM+1;const real nu=(real)4/100,Om=Om_;(void)nu_;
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
      const long*G=gi+4*ig;int nc=G[0],NX=G[2];const void**D=gd+27*ig;const int*comp=(const int*)D[0],*i0=(const int*)D[1];int i00=i0[e];if(i00<0)continue;
      for(int ic=0;ic<nc;ic++)
      {
        int cc=comp[ic];act[cc]=1;
        for(int a=0;a<=4;a++)for(int b=0;b<=4-a;b++)
        {
          int f=id(a,b),na=P1-a,nbb=P1-b,NXb=NX-b,NRa=G[1]-a;const real*c=(const real*)D[2+f]+(size_t)ic*NRa*NXb+(size_t)i00*NXb,*BR=(const real*)D[17+a]+(size_t)e*m*na;const double*XR=(const double*)D[22+a]+(size_t)e*P1*na;
          real fac=1;for(int i=2;i<=a;i++)fac/=i;for(int i=2;i<=b;i++)fac/=i;                                  /* Taylor coefficients */
          if(f){
          for(int q=0;q<m;q++){real*r=rv+q*128;for(int j=0;j<NXb;j++)r[j]=0;for(int i=0;i<na;i++){real w=BR[q*na+i];const real*ci=c+(size_t)i*NXb;for(int j=0;j<NXb;j++)r[j]+=w*ci[j];}}
          for(int q=0;q<m;q++){real*o=tmp+((size_t)f*m+q)*M2,*r=rv+q*128;for(int n=0;n<nxi;n++){const real*C=BX[b]+(size_t)n*m*nbb;for(int s=0;s<m;s++){real v=0;for(int j=0;j<nbb;j++)v+=C[s*nbb+j]*r[n+j];o[n*m+s]=v*fac;}}}
          /* majorants from the Chebyshev coefficients on the cell */
          double t1[P1][128];memset(t1,0,sizeof t1);for(int p=0;p<P1;p++)for(int i=0;i<na;i++){double w=XR[p*na+i];const real*ci=c+(size_t)i*NXb;for(int j=0;j<NXb;j++)t1[p][j]+=w*(double)ci[j];}
          for(int n=0;n<nxi;n++)
          {
            const double*X=XX[b]+(size_t)n*P1*nbb;double cp[P1]={0},cq[P1]={0},mx=0;
            for(int i=0;i<na;i++)for(int j=0;j<nbb;j++)mx=fmax(mx,fabs((double)c[(size_t)i*NXb+n+j]));
            for(int p=0;p<P1-a;p++)for(int q=0;q<nbb;q++){double v=0;for(int j=0;j<nbb;j++)v+=X[q*nbb+j]*t1[p][n+j];v=fabs(v)+1e-14*mx;cp[p]+=v;cq[q]+=v;}
            for(int ir=0;ir<nrho;ir++){double R=rhoV[ir],s1=0,s2=0,w=1;for(int p=0;p<P1;p++,w*=R){double w_=.5*(w+1/w);s1+=cp[p]*w_;s2+=cq[p]*w_;}
              mj[((((size_t)cc*15+f)*nxi+n)*2+0)*nrho+ir]=fac*fmax(s1,mx);mj[((((size_t)cc*15+f)*nxi+n)*2+1)*nrho+ir]=fac*fmax(s2,mx);}
          }}
        }
        for(int q=0;q<m;q++){V nr=set1(nu*rt[17*q]);for(int z=0;z<M2/NV;z++){V P[15];P[0]=set1(0.);for(int f=1;f<15;f++)P[f]=((V*)(tmp+((size_t)f*m+q)*M2))[z];size_t k=(size_t)q*(M2/NV)+z;V*o=F+((size_t)cc*4*m*M2)/NV+4*k;
          o[0]=P[id(0,1)];o[1]=P[id(1,0)];vort(0,P,GG+k,nr,W+(size_t)cc*m*M2/NV+k,o+2,o+3,VS+(size_t)cc*m*M2/NV+k);}}
      }
    }
    /* base flow f sin(theta): W = w sin, w = 24 r^-3 - 48 r^-5 ; viscous bracket v = 576 r^-3 - 2304 r^-5 */
    if(!act[0]){act[0]=1;memset(F,0,sizeof(real)*4*m*M2);memset(W,0,sizeof(real)*m*M2);memset(VS,0,sizeof(real)*m*M2);for(int i=0;i<15*nxi*2*nrho;i++)mj[i]=0;}
    for(int q=0;q<m;q++){real r=rt[17*q+1],r2=rt[17*q],r3=r2/r,r5=r3*r2,f=r-3*r3+2*r5,fr=r+9*r3-10*r5,bw=24*r3-48*r5,bwr=-72*r3+240*r5,bv=576*r3-2304*r5;for(int n=0;n<nxi;n++){real s0=SA[((size_t)e*m+q)*nxi+n],c0=CA[((size_t)e*m+q)*nxi+n];
      const real*R=rt+17*q;real xa=(real)n/nxi,E0=EA[((size_t)e*m+q)*nxi+n],Sa=(E0-1/E0)/2;                       /* Theta at the knot x_a */
      for(int s=0;s<m;s++){int j=n*m+s;size_t k=(size_t)q*(M2/NV)+j/NV;int l=j%NV;(void)l;const Geo*g=GG+k;real E=E0*EL[((size_t)e*m+q)*m+s],d=R[2]*(xg[j]-xa)+R[7]*((E-1/E)/2-Sa),d2=d*d,sd=0,cd=0;for(int i=14;i>=1;i--){sd=(1-sd)*d2/((2*i)*(2*i+1));cd=(1-cd)*d2/((2*i-1)*(2*i));}
        sd=d*(1-sd);cd=1-cd;real si=s0*cd+c0*sd,co=c0*cd-s0*sd,tx=AT(g->tx,l),tr=AT(g->thr,l);V*o=F+4*k;                                    /* sin(theta), cos(theta) */
        AT(o[0],l)+=f*co*tx;AT(o[1],l)+=fr*si+f*co*tr;AT(W[k],l)+=bw*si;AT(o[2],l)+=(bwr-2*bw)*si+bw*co*tr;AT(o[3],l)+=bw*co*tx;AT(VS[k],l)+=nu*bv*si*tx*r2;}}}
    /* products */
    int La=0;for(int k=0;k<=KM;k++)if(act[k?2*k-1:0])La=k;double r_=rl[e];
    for(int i=0;i<nk;i++)
    {
      int k=ko[i];if(r_>=Rend[k]*(1-1e-12)&&k>0){for(int q=0;q<m;q++){memset(gre+(((size_t)i*NE+e)*m+q)*M2,0,sizeof(double)*M2);memset(gim+(((size_t)i*NE+e)*m+q)*M2,0,sizeof(double)*M2);}continue;}
      #define CP(A,l,ix,re,im) {if(l==0){re=(A)[ix];im=set1(0.);}else{int L_=l>0?l:-l;re=(A)[(size_t)(2*L_-1)*ST+ix]*rh;im=(A)[(size_t)(2*L_)*ST+ix]*rh;if(l>0)im=-im;}}
      V rh=set1(sqrtl(.5L));const size_t ST=(size_t)4*m*M2/NV,SW=(size_t)m*M2/NV;
      for(size_t z=0;z<(size_t)m*M2/NV;z++)
      {
        V sr=set1(0.),si=set1(0.);
        for(int l=-La;l<=La;l++){int h=k-l;if(h>La||h<-La)continue;V ar,ai,br,bi,cr,ci,dr,di;CP(F,l,4*z,ar,ai);CP(F,h,4*z+2,br,bi);CP(F,l,4*z+1,cr,ci);CP(F,h,4*z+3,dr,di);sr+=ar*br-ai*bi-cr*dr+ci*di;si+=ar*bi+ai*br-cr*di-ci*dr;}
        int q=z/(M2/NV);real r2=rt[17*q];sr*=set1(r2);si*=set1(r2);
        if(k<=La){V wr,wi,vr,vi;if(k==0){wr=W[z];wi=set1(0.);vr=VS[z];vi=set1(0.);}else{wr=W[(2*k-1)*SW+z]*rh;wi=-W[2*k*SW+z]*rh;vr=VS[(2*k-1)*SW+z]*rh;vi=-VS[2*k*SW+z]*rh;}
          V o=GG[z].tx*set1(k*Om);sr+=-o*wi-vr;si+=o*wr-vi;}
        for(int s=0;s<NV;s++){size_t j=(((size_t)i*NE+e)*m)*M2+z*NV+s;gre[j]=AT(sr,s);gim[j]=AT(si,s);}
      }
    }
    /* majorants, truncation error and rounding error */
    double wsum=0;(void)wsum;
    for(int n=0;n<nxi;n++)
    {
      double best[2][NC+KM+1][2];for(int a=0;a<2;a++)for(int b=0;b<NC+KM+1;b++){best[a][b][0]=best[a][b][1]=1e300;}double G1[NC+KM+1],F1[NC+KM+1];for(int b=0;b<NC+KM+1;b++)G1[b]=F1[b]=1e300;
      for(int md=0;md<2;md++)for(int ir=0;ir<nrho;ir++)
      {
        const double*R=MR+(((size_t)e*2+md)*nrho+ir)*17,*A=MA+((((size_t)e*nxi+n)*2+md)*nrho+ir)*5;V a[5],b[5],g[5];for(int i=0;i<5;i++){a[i]=set1(R[2+i]);b[i]=set1(R[7+i]);g[i]=set1(R[12+i]);}
        Geo gg;geom(1,a,b,g,set1(A[4]),set1(A[0]),set1(A[0]),set1(A[1]),&gg);double f0[4][KM+1],w0[KM+1],v0[KM+1];memset(f0,0,sizeof f0);memset(w0,0,sizeof w0);memset(v0,0,sizeof v0);
        for(int cc=0;cc<NC;cc++){if(!act[cc])continue;int k=(cc+1)/2;real s=cc?sqrtl(.5L):1;V P[15];P[0]=set1(0.);for(int f=1;f<15;f++)P[f]=set1(mj[((((size_t)cc*15+f)*nxi+n)*2+md)*nrho+ir]*s);V w,wr,wx,vs;vort(1,P,&gg,set1(nu*R[0]),&w,&wr,&wx,&vs);
          f0[0][k]+=AT(P[id(0,1)],0);f0[1][k]+=AT(P[id(1,0)],0);f0[2][k]+=AT(wr,0);f0[3][k]+=AT(wx,0);w0[k]+=AT(w,0);v0[k]+=AT(vs,0);}
        double r=R[1],r2=R[0],r3=r2*sqrt(r2),r5=r3*r2,sc=A[2],tx=AT(gg.tx,0),tr=AT(gg.thr,0),f=r+3*r3+2*r5,fr=r+9*r3+10*r5,bw=24*r3+48*r5,bwr=72*r3+240*r5,bv=576*r3+2304*r5;f0[0][0]+=f*sc*tx;f0[1][0]+=fr*sc+f*sc*tr;w0[0]+=bw*sc;f0[2][0]+=(bwr+2*bw)*sc+bw*sc*tr;f0[3][0]+=bw*sc*tx;v0[0]+=nu*bv*sc*tx*r2;
        double rr=rhoV[ir],tm=2*pow(rr,-(m-1))/(rr-1);
        for(int i=0;i<nk;i++){int k=ko[i];double s=0;for(int l=-La;l<=La;l++){int h=abs(k-l),L=abs(l);if(h>La)continue;s+=f0[0][L]*f0[2][h]+f0[1][L]*f0[3][h];}s*=R[0];if(k<=La)s+=k*Om*tx*w0[k]+v0[k];if(s*tm<best[md][i][0])best[md][i][0]=s*tm;if(s<G1[i])G1[i]=s;}
        /* f_k r = sum ( t psi_x , psi_r - Theta_r t psi_x )_l W_h / r^2 */
        double T0=A[1],ht=AT(gg.ht,0);
        for(int k=1;k<=2*La&&k<=KO;k++){double s=0;for(int l=-La;l<=La;l++){int h=abs(k-l),L=abs(l);if(h>La)continue;s+=(T0*f0[0][L]+f0[1][L]+ht*f0[0][L])*w0[h];}s*=R[0];if(s*tm<best[md][k][1])best[md][k][1]=s*tm;if(s<F1[k])F1[k]=s;}
      }
      for(int i=0;i<nk;i++){int k=ko[i];er[((size_t)i*NE+e)*nxi+n]=(r_>=Rend[k]*(1-1e-12)&&k>0)?0.:2*(best[0][i][0]+best[1][i][0])+Nu_*UR*G1[i];}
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
}
