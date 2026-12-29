/* 917, Lemma 4: Gram matrices of the densities L_b = nu chi om(m_b) of the functionals:  int L L , int eps grad L . grad L , int d_r L d_r L , and int (r/400)^0.8 grad L_s . grad L_s for the steady harmonic, r > 400  (mean over the period), at m x m Gauss nodes per cell, with bounds of the interpolation errors (majorants of rgc.c) */
#include "rgc.c"
/* chi (NE,m,3), chm (NE,2,nrho,3): cut-off as in rgc.c ; ep (NE,m): eps at the nodes , epM (NE): upper bound of |eps| near the cell ; e0, e0M: the same for the weight (r/400)^0.8 of the steady harmonic (0 for r < 400) ; wg (m): Gauss weights ; hr (NE) , hx: sizes of the cells ; G (4,nb,nb) ; E2 (4): sum of area x (error)^2 */
void modegram(int m,int nxi,int NE,const real*xg,const real*RT,const real*RH,const real*S2,const real*C2,const real*ET,const real*EA,const real*EL,const real*SA,const real*CA,const double*MR,const double*MA,const double*ME,const double*cr,int nrho,const double*rhoV,int nlow,
  int nb,int ngm,const long*mi,const void**md_,const real*chi,const double*chm,const double*ep,const double*epM,const double*e0,const double*e0M,const double*wg,const double*hr,double hx,double Lam,double*G,double*E2)
{
  const Env EE={m,nxi,nrho,nlow,xg,RT,RH,S2,C2,ET,EA,EL,SA,CA,MR,MA,ME,rhoV,cr},*E=&EE;const int M2=nxi*m;const size_t ST=(size_t)4*m*M2/NV,SW=(size_t)m*M2/NV;const double nu=.04;GT*TY=tables_(m,nxi,nb*ngm,md_);
  #pragma omp parallel
  {
  Flow Y;falloc(E,&Y);Geo*GG=aligned_alloc(64,sizeof(Geo)*(size_t)m*M2/NV);real*tmp=aligned_alloc(64,sizeof(real)*15*(size_t)m*M2),*rv=malloc(sizeof(real)*m*128);const int NCX=11;V*S=aligned_alloc(64,sizeof(V)*(size_t)nb*NCX*3*SW);double*g=calloc((size_t)4*nb*nb,8),e2[4]={0};double*mm=malloc(sizeof(double)*(size_t)nb*nxi*2*nrho*4);
  #pragma omp for schedule(dynamic,1)
  for(int e=0;e<NE;e++)
  {
    const real*rt=RT+(size_t)e*m*17;geocell(E,e,GG);char any[64]={0};
    for(int b=0;b<nb;b++)
    {
      memset(Y.act,0,64);splines(E,e,ngm,mi+(size_t)b*ngm*4,md_+(size_t)b*ngm*53,TY+(size_t)b*ngm,GG,&Y,tmp,rv);
      for(int cc=0;cc<NCX;cc++){V*o=S+((size_t)b*NCX+cc)*3*SW;if(!Y.act[cc]){memset(o,0,sizeof(V)*3*SW);continue;}any[cc]=1;
        for(int q=0;q<m;q++){double r2=rt[17*q],r1=sqrt(r2),c0=chi[((size_t)e*m+q)*3],c1=chi[((size_t)e*m+q)*3+1];
          for(int z=0;z<M2/NV;z++){size_t k=(size_t)q*(M2/NV)+z;V w=Y.W[(size_t)cc*SW+k],f2=Y.F[(size_t)cc*ST+4*k+2],f3=Y.F[(size_t)cc*ST+4*k+3];V da;for(int s=0;s<NV;s++)AT(da,s)=sqrt(2*hr[e]*hx/4*wg[q]*wg[(z*NV+s)%m]*AT(GG[k].tx,s)/r2);
            V L=set1(nu*r2*c0)*w,Lr=set1(nu*r2)*(set1(c0)*f2+set1(c1)*w),Lx=set1(nu*r2*c0)*f3;o[k]=L*da;o[SW+k]=(Lr-GG[k].ht*Lx)*set1(r1)*da;o[2*SW+k]=Lx/GG[k].tx*set1(r1)*da;}}}
      for(int n=0;n<nxi;n++)for(int md=0;md<2;md++)for(int ir=0;ir<nrho;ir++){Geo gg;double f0[4][KM+1],w0[KM+1],v0[KM+1];majo(E,e,n,md,ir,&Y,0,0,0,&gg,f0,w0,v0);const double*R=MR+(((size_t)e*2+md)*nrho+ir)*17,*cm=chm+(((size_t)e*2+md)*nrho+ir)*3;double t0=(MA+((((size_t)e*nxi+n)*2+md)*nrho+ir)*5)[1],r2=R[0],r1=sqrt(r2);
        double hw=cr[2*e+1],rr=rhoV[ir],rw=(md==0?hw*(rr+1/rr)/2:hw)*(1+1e-12),da=exp(cr[2*e]+rw)*sqrt(AT(gg.tx,0)),a=0,b_=0,c=0,d0=0;for(int k=0;k<=KM;k++){double s=k?2:1,x=nu*r2*cm[0]*w0[k],y=nu*r2*(cm[0]*f0[2][k]+cm[1]*w0[k]),z=nu*r2*cm[0]*f0[3][k],p=(y+AT(gg.ht,0)*z)*r1,q=z*t0*r1;a+=s*x*x;b_+=s*p*p;c+=s*q*q;if(!k)d0=p*p+q*q;}
        double*o=mm+(((size_t)b*nxi+n)*2*nrho+md*nrho+ir)*4;o[0]=a*da*da;o[1]=b_*da*da;o[2]=c*da*da;o[3]=d0*da*da;}
    }
    for(int n=0;n<nxi;n++){double er[4]={0};for(int md=0;md<2;md++){double best[4]={1e300,1e300,1e300,1e300};for(int ir=0;ir<nrho;ir++){double s[4]={0},x=2*pow(rhoV[ir],-(m-1))/(rhoV[ir]-1);for(int b=0;b<nb;b++)for(int i=0;i<4;i++)s[i]+=mm[(((size_t)b*nxi+n)*2*nrho+md*nrho+ir)*4+i];double v[4]={sqrt(s[0])*x,sqrt((s[1]+s[2])*epM[e])*x,sqrt(s[1])*x,sqrt(s[3]*e0M[e])*x};for(int i=0;i<4;i++)best[i]=fmin(best[i],v[i]);}
        double L=md?Lam*(1+Lam):1+Lam;for(int i=0;i<4;i++)er[i]+=L*best[i];}
      for(int i=0;i<4;i++)e2[i]+=2*hr[e]*hx*er[i]*er[i];}
    for(int cc=0;cc<NCX;cc++){if(!any[cc])continue;for(int b=0;b<nb;b++)for(int a=0;a<=b;a++){const V*x=S+((size_t)b*NCX+cc)*3*SW,*y=S+((size_t)a*NCX+cc)*3*SW;V s0=set1(0.);double sg=0,sr=0,s4=0;for(size_t k=0;k<SW;k++)s0+=x[k]*y[k];
        for(int q=0;q<m;q++){V s1=set1(0.),s2=s1;for(size_t k=(size_t)q*(M2/NV);k<(size_t)(q+1)*(M2/NV);k++){s1+=x[SW+k]*y[SW+k];s2+=x[2*SW+k]*y[2*SW+k];}double u=_mm512_reduce_add_pd((__m512d)s1),v=_mm512_reduce_add_pd((__m512d)s2);sr+=u;sg+=(u+v)*ep[(size_t)e*m+q];if(!cc)s4+=(u+v)*e0[(size_t)e*m+q];}
        g[b*nb+a]+=_mm512_reduce_add_pd((__m512d)s0);g[(size_t)nb*nb+b*nb+a]+=sg;g[(size_t)2*nb*nb+b*nb+a]+=sr;g[(size_t)3*nb*nb+b*nb+a]+=s4;}}
  }
  #pragma omp critical
  {for(size_t i=0;i<(size_t)4*nb*nb;i++)G[i]+=g[i];for(int i=0;i<4;i++)E2[i]+=e2[i];}
  ffree(&Y);free(GG);free(tmp);free(rv);free(S);free(g);free(mm);
  }
}
