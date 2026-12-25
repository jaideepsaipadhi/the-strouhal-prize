// 907: angular/time coupling matrices.  basis a: Re[z_a e^{ik tau}] trig_a(m th), part 0: z=1, part 1: z=i.   term c: type 0 T,1 T_th,2 T_thth,3 T_t,4 T_t th
// Cc[i][kap][mu], Cs: complex sums over the grid of Q_i e^{i kap tau} cos/sin(mu th), kap=0..2KH, mu=0..2MX  (i = index of the packed symmetric 8x8 entry).
// out[d][a][b] (one fixed left term c, all right terms d) = sum_grid T^c_a Q_{ic,id} T^d_b
#include <math.h>
typedef double D;
static inline void fac(int ty,int k,int part,int odd,int m,D Om,D*zr,D*zi,int*tr,D*g){ // value = g*Re[(zr+i zi)e^{ik tau}]*trig(tr:0 sin,1 cos)
 D r=part?0:1,i=part?1:0;*g=1;*tr=odd?0:1;
 if(ty==1||ty==4){*g=odd?m:-m;*tr=odd?1:0;} if(ty==2)*g=-(D)m*m; if(ty>=3){D r2=-k*Om*i,i2=k*Om*r;r=r2;i=i2;} *zr=r;*zi=i;}
void asmc(int A,const int*K,const int*P,const int*M,int c_ty,int nd,const int*d_ty,const int*qi,int nk,int nmu,const D*Cc,const D*Cs,D Om,D*out){
 #pragma omp parallel for schedule(dynamic,8)
 for(int a=0;a<A;a++){D zr,zi,g;int tr;fac(c_ty,K[a],P[a],K[a]%2==0,M[a],Om,&zr,&zi,&tr,&g);
  for(int d=0;d<nd;d++){const D*cc=Cc+2L*nk*nmu*qi[d],*cs=Cs+2L*nk*nmu*qi[d];D*o=out+((long)d*A+a)*A;
   for(int b=0;b<A;b++){D yr,yi,h;int ts;fac(d_ty[d],K[b],P[b],K[b]%2==0,M[b],Om,&yr,&yi,&ts,&h);if(g==0||h==0){o[b]=0;continue;}
    int mp=M[a]+M[b],md=M[a]-M[b],am=md<0?-md:md;D sg=md<0?-1:1,s=0;
    // tau: Re[Z e^{ik}]Re[Y e^{ik'}] = 1/2 Re[ZY e^{i(k+k')} + Z conj(Y) e^{i(k-k')}]
    D pr=zr*yr-zi*yi,pi=zr*yi+zi*yr,qr=zr*yr+zi*yi,qim=zi*yr-zr*yi;int kp=K[a]+K[b],kd=K[a]-K[b];if(kd<0){kd=-kd;qim=-qim;}
    #define GET(C,k,m,r,i) (r*C[2*((k)*nmu+(m))]-i*C[2*((k)*nmu+(m))+1])
    #define TT(C,m) (.5*(GET(C,kp,m,pr,pi)+GET(C,kd,m,qr,qim)))
    if(tr==0&&ts==0)s=.5*(TT(cc,am)-TT(cc,mp)); else if(tr==1&&ts==1)s=.5*(TT(cc,am)+TT(cc,mp)); else if(tr==0&&ts==1)s=.5*(TT(cs,mp)+sg*TT(cs,am)); else s=.5*(TT(cs,mp)-sg*TT(cs,am));
    o[b]=g*h*s;}}}}
