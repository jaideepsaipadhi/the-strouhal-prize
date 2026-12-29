/* 916: linear algebra in double-double arithmetic (pairs hi + lo, u = 2^-53, relative precision about u^2), AVX-512.
   One accumulation  s += a b  (madd) has an absolute error of at most 8 u^2 (|s| + |a||b|):  the product a_h b_h is split exactly, a_l b_l is dropped, the additions are TwoSum and Fast2Sum ("sloppy" addition: the error is small compared with |s| + |a b| , not with the sum).
   dd_gemm: C += sg A B ;  dd_chol: A = L L^T (lower triangle, blocked) ;  dd_trsm: B := L^-1 B .   Matrices are row-major. */
#include <immintrin.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define NB 64
#define W 16
typedef __m512d V;
#define FMS _mm512_fmsub_pd
#define FMA _mm512_fmadd_pd
#define S1 _mm512_set1_pd
static inline __attribute__((always_inline)) void madd(V*sh,V*sl,V ah,V al,V bh,V bl)
{ V p=ah*bh,e=FMS(ah,bh,p);e=FMA(ah,bl,e);e=FMA(al,bh,e);V s=*sh+p,bb=s-*sh,t=(*sh-(s-bb))+(p-bb);t=t+(*sl+e);V r=s+t;*sl=t-(r-s);*sh=r; }
typedef struct {double h,l;} D;
static inline D dadd(D a,D b){double s=a.h+b.h,bb=s-a.h,t=(a.h-(s-bb))+(b.h-bb);double u=a.l+b.l;t+=u;double r=s+t;D o={r,t-(r-s)};return o;}
static inline D dneg(D a){D o={-a.h,-a.l};return o;}
static inline D dmul(D a,D b){double p=a.h*b.h,e=fma(a.h,b.h,-p);e+=a.h*b.l+a.l*b.h;double r=p+e;D o={r,e-(r-p)};return o;}
static inline D ddiv(D a,D b){double q=a.h/b.h;D Q={q,0};D r=dadd(a,dneg(dmul(Q,b)));double q2=r.h/b.h;D Q2={q2,0};r=dadd(r,dneg(dmul(Q2,b)));double q3=r.h/b.h;D o=dadd(Q,Q2),Q3={q3,0};return dadd(o,Q3);}
static inline D dsqrt_(D a){double x=1/sqrt(a.h),y=a.h*x;D Y={y,0};D r=dadd(a,dneg(dmul(Y,Y)));double c=r.h*x*.5;D C={c,0};D s=dadd(Y,C);r=dadd(a,dneg(dmul(s,s)));D C2={r.h*x*.5,0};return dadd(s,C2);}
/* C (p x q) += sg * sum_k a_ik b_kj , a_ik = A[i*ri + k*rk] ; lower: only the tiles that meet j <= i + off */
static void gemm_(long p,long q,long K,const double*Ah,const double*Al,long ri,long rk,const double*Bh,const double*Bl,long ldb,double*Ch,double*Cl,long ldc,double sg,int lower)
{
  if(p<=0||q<=0||K<=0)return;
  #pragma omp parallel
  {
    double*Ph=aligned_alloc(64,sizeof(double)*NB*W),*Pl=aligned_alloc(64,sizeof(double)*NB*W);
    #pragma omp for schedule(dynamic,1)
    for(long j0=0;j0<q;j0+=W)
    {
      long w=q-j0<W?q-j0:W;
      for(long k0=0;k0<K;k0+=NB)
      {
        long nk=K-k0<NB?K-k0:NB;for(long k=0;k<nk;k++){const double*bh=Bh+(k0+k)*ldb+j0,*bl=Bl+(k0+k)*ldb+j0;for(long s=0;s<w;s++){Ph[k*W+s]=sg*bh[s];Pl[k*W+s]=sg*bl[s];}for(long s=w;s<W;s++)Ph[k*W+s]=Pl[k*W+s]=0;}
        for(long i0=lower?(j0/4)*4:0;i0<p;i0+=4)
        {
          int ni=p-i0<4?p-i0:4;V h[4][2],l[4][2];double tmp[W] __attribute__((aligned(64)));
          for(int i=0;i<ni;i++){double*ch=Ch+(i0+i)*ldc+j0,*cl=Cl+(i0+i)*ldc+j0;if(w==W){h[i][0]=_mm512_loadu_pd(ch);h[i][1]=_mm512_loadu_pd(ch+8);l[i][0]=_mm512_loadu_pd(cl);l[i][1]=_mm512_loadu_pd(cl+8);}
            else{memset(tmp,0,sizeof tmp);memcpy(tmp,ch,w*8);h[i][0]=_mm512_load_pd(tmp);h[i][1]=_mm512_load_pd(tmp+8);memset(tmp,0,sizeof tmp);memcpy(tmp,cl,w*8);l[i][0]=_mm512_load_pd(tmp);l[i][1]=_mm512_load_pd(tmp+8);}}
          for(int i=0;i<ni;i++){V h0=h[i][0],h1=h[i][1],l0=l[i][0],l1=l[i][1];const double*ah=Ah+(i0+i)*ri+k0*rk,*al=Al+(i0+i)*ri+k0*rk;
            for(long k=0;k<nk;k++){V a=S1(ah[k*rk]),b=S1(al[k*rk]);madd(&h0,&l0,a,b,_mm512_load_pd(Ph+k*W),_mm512_load_pd(Pl+k*W));madd(&h1,&l1,a,b,_mm512_load_pd(Ph+k*W+8),_mm512_load_pd(Pl+k*W+8));}
            h[i][0]=h0;h[i][1]=h1;l[i][0]=l0;l[i][1]=l1;}
          for(int i=0;i<ni;i++){double*ch=Ch+(i0+i)*ldc+j0,*cl=Cl+(i0+i)*ldc+j0;if(w==W){_mm512_storeu_pd(ch,h[i][0]);_mm512_storeu_pd(ch+8,h[i][1]);_mm512_storeu_pd(cl,l[i][0]);_mm512_storeu_pd(cl+8,l[i][1]);}
            else{_mm512_store_pd(tmp,h[i][0]);_mm512_store_pd(tmp+8,h[i][1]);memcpy(ch,tmp,w*8);_mm512_store_pd(tmp,l[i][0]);_mm512_store_pd(tmp+8,l[i][1]);memcpy(cl,tmp,w*8);}}
        }
      }
    }
    free(Ph);free(Pl);
  }
}
void dd_gemm(long p,long q,long K,const double*Ah,const double*Al,long ri,long rk,const double*Bh,const double*Bl,long ldb,double*Ch,double*Cl,long ldc,double sg,int lower){gemm_(p,q,K,Ah,Al,ri,rk,Bh,Bl,ldb,Ch,Cl,ldc,sg,lower);}
/* rows of B (n x m) := L^-1 B , n <= NB */
static void tri(long n,long m,const double*Lh,const double*Ll,long ldl,double*Bh,double*Bl,long ldb)
{
  #pragma omp parallel for schedule(static)
  for(long j0=0;j0<m;j0+=512)
  {
    long w=m-j0<512?m-j0:512;double*x=aligned_alloc(64,sizeof(double)*512*2);
    for(long i=0;i<n;i++)
    {
      double*bh=Bh+i*ldb+j0,*bl=Bl+i*ldb+j0;memset(x,0,sizeof(double)*1024);memcpy(x,bh,w*8);memcpy(x+512,bl,w*8);
      for(long k=0;k<i;k++){V a=S1(-Lh[i*ldl+k]),b=S1(-Ll[i*ldl+k]);const double*ch=Bh+k*ldb+j0,*cl=Bl+k*ldb+j0;long s=0;for(;s+8<=w;s+=8){V h=_mm512_load_pd(x+s),l=_mm512_load_pd(x+512+s);madd(&h,&l,a,b,_mm512_loadu_pd(ch+s),_mm512_loadu_pd(cl+s));_mm512_store_pd(x+s,h);_mm512_store_pd(x+512+s,l);}
        for(;s<w;s++){D c={x[s],x[512+s]},p={-Lh[i*ldl+k],-Ll[i*ldl+k]},q={ch[s],cl[s]};c=dadd(c,dmul(p,q));x[s]=c.h;x[512+s]=c.l;}}
      D d={Lh[i*ldl+i],Ll[i*ldl+i]},one={1,0},r=ddiv(one,d);for(long s=0;s<w;s++){D c={x[s],x[512+s]};c=dmul(c,r);bh[s]=c.h;bl[s]=c.l;}
    }
    free(x);
  }
}
void dd_trsm(long n,long m,const double*Lh,const double*Ll,long ldl,double*Bh,double*Bl,long ldb)
{
  for(long k=0;k<n;k+=NB){long nb=n-k<NB?n-k:NB;tri(nb,m,Lh+k*ldl+k,Ll+k*ldl+k,ldl,Bh+k*ldb,Bl+k*ldb,ldb);long r=n-k-nb;gemm_(r,m,nb,Lh+(k+nb)*ldl+k,Ll+(k+nb)*ldl+k,ldl,1,Bh+k*ldb,Bl+k*ldb,ldb,Bh+(k+nb)*ldb,Bl+(k+nb)*ldb,ldb,-1.,0);}
}
/* lower Cholesky factor in place (the strict upper triangle is set to zero).  A pivot d <= 0 in column j is replaced by d + s^2 , s = (2|d|)^(1/2) rounded (idx, sig: at most mx of them, *cnt: their number) ; returns 0, or j+1 if there are more */
long dd_chol(long n,double*Ah,double*Al,long lda,long mx,long*idx,double*sig,long*cnt)
{
  double*Xh=aligned_alloc(64,sizeof(double)*NB*(n+8)),*Xl=aligned_alloc(64,sizeof(double)*NB*(n+8));long info=0;
  for(long k=0;k<n&&!info;k+=NB)
  {
    long nb=n-k<NB?n-k:NB;double*h=Ah+k*lda+k,*l=Al+k*lda+k;
    for(long j=0;j<nb&&!info;j++)
    {
      D d={h[j*lda+j],l[j*lda+j]};for(long s=0;s<j;s++){D a={h[j*lda+s],l[j*lda+s]};d=dadd(d,dneg(dmul(a,a)));}
      if(!(d.h>0)){if(*cnt>=mx||!(d.h>-1e300)){info=k+j+1;break;}double q=sqrt(2*fabs(d.h))+1e-18;D e={q*q,fma(q,q,-(q*q))};d=dadd(d,e);idx[*cnt]=k+j;sig[(*cnt)++]=q;}D r=dsqrt_(d),one={1,0},ri=ddiv(one,r);h[j*lda+j]=r.h;l[j*lda+j]=r.l;
      for(long i=j+1;i<nb;i++){D c={h[i*lda+j],l[i*lda+j]};for(long s=0;s<j;s++){D a={h[i*lda+s],l[i*lda+s]},b={h[j*lda+s],l[j*lda+s]};c=dadd(c,dneg(dmul(a,b)));}c=dmul(c,ri);h[i*lda+j]=c.h;l[i*lda+j]=c.l;}
    }
    if(info)break;long r=n-k-nb;if(r<=0)break;
    for(long i=0;i<r;i++)for(long j=0;j<nb;j++){Xh[j*r+i]=Ah[(k+nb+i)*lda+k+j];Xl[j*r+i]=Al[(k+nb+i)*lda+k+j];}
    tri(nb,r,h,l,lda,Xh,Xl,r);for(long i=0;i<r;i++)for(long j=0;j<nb;j++){Ah[(k+nb+i)*lda+k+j]=Xh[j*r+i];Al[(k+nb+i)*lda+k+j]=Xl[j*r+i];}
    gemm_(r,r,nb,Xh,Xl,1,r,Xh,Xl,r,Ah+(k+nb)*lda+k+nb,Al+(k+nb)*lda+k+nb,lda,-1.,1);
  }
  for(long i=0;i<n;i++)for(long j=i+1;j<n;j++)Ah[i*lda+j]=Al[i*lda+j]=0;
  free(Xh);free(Xl);return info;
}
