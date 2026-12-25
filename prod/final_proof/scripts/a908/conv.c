// 908: N_k = sum_l [ W_l z^ x u_{k-l} + o_l z^ x U_{k-l} ]  (z^ x (a_r,a_t) = (-a_t,a_r)) at every point; harmonics 0..K, negative ones by conjugation.
// arrays: U,V (base velocity r,t), W (base vorticity), u,v,o (perturbation): (K+1, nl, ns) complex; nk[k] = number of radial lines on which harmonic k lives (zero beyond).
// self=1: nonlinear term W z^ x U (base with itself, counted once).
#include <complex.h>
typedef double complex Z;
void conv(int K,long nl,long ns,const long*nk,const Z*U,const Z*V,const Z*W,const Z*u,const Z*v,const Z*o,int self,Z*Nr,Z*Nt){
 #pragma omp parallel for schedule(static)
 for(long i=0;i<nl;i++){
  for(int k=0;k<=K;k++)if(i<nk[k]){
   Z*nr=Nr+(k*nl+i)*ns,*nt=Nt+(k*nl+i)*ns;for(long s=0;s<ns;s++)nr[s]=nt[s]=0;
   for(int l=-K;l<=K;l++){int j=k-l;int al=l<0?-l:l,aj=j<0?-j:j;if(aj>K||i>=nk[al]||i>=nk[aj])continue;
    #define P(A,a) (A+((long)(a)*nl+i)*ns)
    const Z*Wl=P(W,al),*Uj=P(U,aj),*Vj=P(V,aj);
    #define CJ(x,q) (q<0?conj(x):(x))
    if(self){for(long s=0;s<ns;s++){Z w=CJ(Wl[s],l);nr[s]-=w*CJ(Vj[s],j);nt[s]+=w*CJ(Uj[s],j);}}
    else{const Z*ol=P(o,al),*uj=P(u,aj),*vj=P(v,aj);for(long s=0;s<ns;s++){Z w=CJ(Wl[s],l),q=CJ(ol[s],l);nr[s]-=w*CJ(vj[s],j)+q*CJ(Vj[s],j);nt[s]+=w*CJ(uj[s],j)+q*CJ(Uj[s],j);}}}}}}
