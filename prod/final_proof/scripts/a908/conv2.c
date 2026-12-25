// 908: as conv.c, with separate arrays per harmonic: U[k] has nk[k] radial lines of ns points.   N_k = sum_l W_l z^ x u_{k-l} + o_l z^ x U_{k-l};  self=1: W z^ x U.
#include <complex.h>
typedef double complex Z;
#define CJ(x,q) (q<0?conj(x):(x))
void conv(int K,long ns,const long*nk,Z*const*U,Z*const*V,Z*const*W,Z*const*u,Z*const*v,Z*const*o,int self,Z*const*Nr,Z*const*Nt){
 #pragma omp parallel for schedule(dynamic,16)
 for(long i=0;i<nk[0];i++) for(int k=0;k<=K;k++)if(i<nk[k]){
   Z*nr=Nr[k]+i*ns,*nt=Nt[k]+i*ns;for(long s=0;s<ns;s++)nr[s]=nt[s]=0;
   for(int l=-K;l<=K;l++){int j=k-l,al=l<0?-l:l,aj=j<0?-j:j;if(aj>K||i>=nk[al]||i>=nk[aj])continue;
    const Z*Wl=W[al]+i*ns,*Uj=U[aj]+i*ns,*Vj=V[aj]+i*ns;
    if(self){for(long s=0;s<ns;s++){Z w=CJ(Wl[s],l);nr[s]-=w*CJ(Vj[s],j);nt[s]+=w*CJ(Uj[s],j);}}
    else{const Z*ol=o[al]+i*ns,*uj=u[aj]+i*ns,*vj=v[aj]+i*ns;for(long s=0;s<ns;s++){Z w=CJ(Wl[s],l),q=CJ(ol[s],l);nr[s]-=w*CJ(vj[s],j)+q*CJ(Vj[s],j);nt[s]+=w*CJ(uj[s],j)+q*CJ(Uj[s],j);}}}}}
