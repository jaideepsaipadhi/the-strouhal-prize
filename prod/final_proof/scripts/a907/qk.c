// out = Q p pointwise; Q symmetric 8x8 packed (36 floats), fields are (8,N) double
#include <stddef.h>
void qk(size_t N,const float*restrict Q,const double*restrict P,double*restrict O){
 #pragma omp parallel for schedule(static)
 for(size_t b=0;b<N;b+=256){size_t e=b+256<N?b+256:N;
  for(size_t i=b;i<e;i++){double p[8],o[8]={0};const float*q=Q+36*i;for(int a=0;a<8;a++)p[a]=P[a*N+i];
   int n=0;for(int a=0;a<8;a++){o[a]+=q[n++]*p[a];for(int c=a+1;c<8;c++){double v=q[n++];o[a]+=v*p[c];o[c]+=v*p[a];}}
   for(int a=0;a<8;a++)O[a*N+i]=o[a];}}}
