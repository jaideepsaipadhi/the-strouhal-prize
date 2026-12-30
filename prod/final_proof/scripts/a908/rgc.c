/* 915: residuals of the approximate solutions x_b (b = 0..nb-1):  g = strong form of  L x + d d_tau ubar - e ,  e(z) = nu int om(m) om(z) , at Gauss nodes, with majorants (see rg.c, whose static functions and conventions are used).
   L is the linearisation at the orbit ubar.  Flow 1 = orbit (groups gi,gd, explicit part), flow 2 = x_b (groups ci,cd ; explicit part: a combination of the tangent vectors of the explicit wake), flow 3 = mode m_b (viscous term only). */
#include "rg.c"
#define NCM (2*KM+1)
typedef struct {int m,nxi,nrho,nlow;const real*xg,*RT,*RH,*S2,*C2,*ET,*EA,*EL,*SA,*CA;const double*MR,*MA,*ME,*rhoV,*cr;} Env;       /* cr: (NE,2) centre and half width of the cells in rho */
typedef struct {V*F,*W,*VS;double*mj;char act[64];} Flow;
static void falloc(const Env*E,Flow*f){size_t q=(size_t)E->m*E->nxi*E->m;f->F=aligned_alloc(64,NCM*4*q*sizeof(real));f->W=aligned_alloc(64,NCM*q*sizeof(real));f->VS=aligned_alloc(64,NCM*q*sizeof(real));f->mj=malloc(sizeof(double)*(size_t)NCM*15*E->nxi*2*E->nrho);}
static void ffree(Flow*f){free(f->F);free(f->W);free(f->VS);free(f->mj);}
static void on(const Env*E,Flow*f,int cc){if(f->act[cc])return;f->act[cc]=1;size_t q=(size_t)E->m*E->nxi*E->m;memset(f->F+cc*4*q/NV,0,sizeof(real)*4*q);memset(f->W+cc*q/NV,0,sizeof(real)*q);memset(f->VS+cc*q/NV,0,sizeof(real)*q);memset(f->mj+(size_t)cc*15*E->nxi*2*E->nrho,0,sizeof(double)*15*E->nxi*2*E->nrho);}
static void geocell(const Env*E,int e,Geo*GG)
{
  int m=E->m,nxi=E->nxi,M2=nxi*m;
  for(int q=0;q<m;q++){const real*R=E->RT+((size_t)e*m+q)*17;V a[5],b[5],g[5];for(int i=0;i<5;i++){a[i]=set1(R[2+i]);b[i]=set1(R[7+i]);g[i]=set1(R[12+i]);}
    for(int z=0;z<M2/NV;z++){V x,S0,H0;for(int s=0;s<NV;s++){int j=z*NV+s,n=j/m;real Q=E->EA[((size_t)e*m+q)*nxi+n]*E->EL[((size_t)e*m+q)*m+j%m],Ei=1/Q;AT(x,s)=E->xg[j];AT(S0,s)=(Q-Ei)/2;AT(H0,s)=(Q+Ei)/2;}
      geom(0,a,b,g,x,S0,H0,set1(0.),GG+(size_t)q*(M2/NV)+z);}}
}
/* fields of the splines (as in rgblock) */
static void splines(const Env*E,int e,int ng,const long*gi,const void**gd,const GT*T,const Geo*GG,Flow*f,real*tmp,real*rv)
{
  const real nu=(real)4/100;int m=E->m,nxi=E->nxi,M2=nxi*m,nrho=E->nrho;const real*rt=E->RT+(size_t)e*m*17;const double*rhoV=E->rhoV;V*F=f->F,*W=f->W,*VS=f->VS;double*mj=f->mj;double WP[8][16] __attribute__((aligned(64)));for(int ir=0;ir<nrho;ir++){double w=1;for(int p=0;p<16;p++,w*=rhoV[ir])WP[ir][p]=p<P1?.5*(w+1/w):0;}
  for(int ig=0;ig<ng;ig++)
  {
    const long*G=gi+4*ig;int nc=G[0],NX=G[2];const void**D=gd+53*ig;const int*jx=(const int*)D[37];const int*comp=(const int*)D[0],*i0=(const int*)D[1];int i00=i0[e];if(i00<0)continue;
    for(int ic=0;ic<nc;ic++)
    {
      int cc=comp[ic];on(E,f,cc);
      for(int a=0;a<=4;a++)for(int b=0;b<=4-a;b++)
      {
        int q_=id(a,b),na=P1-a,nbb=P1-b,NXb=NX-b,NRa=G[1]-a;const real*c=(const real*)D[2+q_]+(size_t)ic*NRa*NXb+(size_t)i00*NXb,*BR=(const real*)D[17+a]+(size_t)e*m*na;const double*XR=(const double*)D[22+a]+(size_t)e*P1*na;
        real fac=1;for(int i=2;i<=a;i++)fac/=i;for(int i=2;i<=b;i++)fac/=i;
        if(q_){
        for(int q=0;q<m;q++){real*r=rv+q*128;for(int j=0;j<NXb;j++)r[j]=0;for(int i=0;i<na;i++){real w=BR[q*na+i];const real*ci=c+(size_t)i*NXb;for(int j=0;j<NXb;j++)r[j]+=w*ci[j];}}
        for(int q=0;q<m;q++){real*o=tmp+((size_t)q_*m+q)*M2,*r=rv+q*128;for(int n=0;n<nxi;n++){const real*C=T[ig].bt[b]+(size_t)n*nbb*16,*rn=r+jx[n];V a0=set1(0.),a1=a0;const V*c_=(const V*)C;for(int j=0;j<nbb;j++){V w=set1(rn[j]);a0+=c_[2*j]*w;a1+=c_[2*j+1]*w;}a0*=set1(fac);a1*=set1(fac);if(m>=8){_mm512_storeu_pd(o+n*m,(__m512d)a0);_mm512_mask_storeu_pd(o+n*m+8,(__mmask8)((1u<<(m-8))-1),(__m512d)a1);}else _mm512_mask_storeu_pd(o+n*m,(__mmask8)((1u<<m)-1),(__m512d)a0);}}
        double t1[P1][128];memset(t1,0,sizeof t1);for(int p=0;p<P1;p++)for(int i=0;i<na;i++){double w=XR[p*na+i];const real*ci=c+(size_t)i*NXb;for(int j=0;j<NXb;j++)t1[p][j]+=w*(double)ci[j];}
        double mc[128];for(int j=0;j<NXb;j++){mc[j]=0;for(int i=0;i<na;i++)mc[j]=fmax(mc[j],fabs((double)c[(size_t)i*NXb+j]));}
        const double*ce=(const double*)D[38+q_]+(size_t)ic*NRa+i00;double me=0;for(int i=0;i<na;i++)me=fmax(me,ce[i]);
        for(int n=0;n<nxi;n++)
        {
          const double*X=T[ig].xt[b]+(size_t)n*nbb*16;const int n_=jx[n];double cp[16] __attribute__((aligned(64)))={0},mx=0;V q0=set1(0.),q1=q0;for(int j=0;j<nbb;j++)mx=mc[n_+j]>mx?mc[n_+j]:mx;const V ad=set1(1e-14*mx+2*me*UR);const V m1b=set1(1.),m2=(V)_mm512_maskz_mov_pd((__mmask8)((1u<<(nbb-8))-1),_mm512_set1_pd(1.));
          for(int p=0;p<P1-a;p++){V a0=set1(0.),a1=a0;const V*x_=(const V*)X;const double*t_=t1[p]+n_;for(int j=0;j<nbb;j++){V w=set1(t_[j]);a0+=x_[2*j]*w;a1+=x_[2*j+1]*w;}a0=((V)_mm512_abs_pd((__m512d)a0)+ad)*m1b;a1=((V)_mm512_abs_pd((__m512d)a1)+ad)*m2;q0+=a0;q1+=a1;cp[p]=_mm512_reduce_add_pd((__m512d)(a0+a1));}
          for(int ir=0;ir<nrho;ir++){const V*wp=(const V*)WP[ir];double s1=_mm512_reduce_add_pd((__m512d)(((V*)cp)[0]*wp[0]+((V*)cp)[1]*wp[1])),s2=_mm512_reduce_add_pd((__m512d)(q0*wp[0]+q1*wp[1])),mr=ir?mx:mx+me;
            mj[((((size_t)cc*15+q_)*nxi+n)*2+0)*nrho+ir]+=fac*fmax(s1,mr);mj[((((size_t)cc*15+q_)*nxi+n)*2+1)*nrho+ir]+=fac*fmax(s2,mr);}
        }}
      }
      for(int q=0;q<m;q++){V nr=set1(nu*rt[17*q]);for(int z=0;z<M2/NV;z++){V P[15];P[0]=set1(0.);for(int i=1;i<15;i++)P[i]=((V*)(tmp+((size_t)i*m+q)*M2))[z];size_t k=(size_t)q*(M2/NV)+z;V*o=F+((size_t)cc*4*m*M2)/NV+4*k;
        V w,wr,wx,vs;vort(0,P,GG+k,nr,&w,&wr,&wx,&vs);o[0]+=P[id(0,1)];o[1]+=P[id(1,0)];W[(size_t)cc*m*M2/NV+k]+=w;o[2]+=wr;o[3]+=wx;VS[(size_t)cc*m*M2/NV+k]+=vs;}}
    }
  }
}
/* explicit part of harmonic 0 (as in rgblock) with the tables XT (one cell) and PQ of this flow */
static int explicit0(const Env*E,int e,const real*XT,const real*PQ,const Geo*GG,Flow*f)
{
  const real nu=(real)4/100;int m=E->m,nxi=E->nxi,M2=nxi*m,nlow=E->nlow;const real*rt=E->RT+(size_t)e*m*17;V*F=f->F,*W=f->W,*VS=f->VS;const int far=XT[(size_t)(m-1)*NXT+5]>0||XT[(size_t)(m-1)*NXT+10]>0;if(!far&&XT[0]==0)return 0;on(E,f,0);
  for(int q=0;q<m;q++){const real*Xt=XT+(size_t)q*NXT,*R=rt+17*q;real r2=rt[17*q];for(int n=0;n<nxi;n++){size_t ia=((size_t)e*m+q)*nxi+n;real s0=E->SA[ia],c0=E->CA[ia],s2=E->S2[ia],c2=E->C2[ia];
    real xa=(real)n/nxi,E0=E->EA[ia],Sa=(E0-1/E0)/2,tha=R[2]*xa+R[7]*Sa;
    for(int s=0;s<m;s++){int j=n*m+s;size_t k=(size_t)q*(M2/NV)+j/NV;int l=j%NV;(void)l;const Geo*g=GG+k;real Q=E0*E->EL[((size_t)e*m+q)*m+s],d=R[2]*(E->xg[j]-xa)+R[7]*((Q-1/Q)/2-Sa),d2=d*d,sd=0,cd=0;for(int i=14;i>=1;i--){sd=(1-sd)*d2/((2*i)*(2*i+1));cd=(1-cd)*d2/((2*i-1)*(2*i));}
      sd=d*(1-sd);cd=1-cd;real si=s0*cd+c0*sd,co=c0*cd-s0*sd,tx=AT(g->tx,l),tr=AT(g->thr,l);V*o=F+4*k;
      if(Xt[0]!=0){AT(o[0],l)+=Xt[0]*co*tx;AT(o[1],l)+=Xt[1]*si+Xt[0]*co*tr;AT(W[k],l)+=Xt[2]*si;AT(o[2],l)+=(Xt[3]-2*Xt[2])*si+Xt[2]*co*tr;AT(o[3],l)+=Xt[2]*co*tx;AT(VS[k],l)+=nu*Xt[4]*si*tx*r2;}
      if(far){
        real h=d/2,h2=h*h,sh=0,ch=0;for(int i=12;i>=1;i--){sh=(1-sh)*h2/((2*i)*(2*i+1));ch=(1-ch)*h2/((2*i-1)*(2*i));}sh=h*(1-sh);ch=1-ch;
        real er=Xt[NXT-1]*(c2*ch-s2*sh),ei=-Xt[NXT-1]*(s2*ch+c2*sh);
        real lr=E->RH[(size_t)e*m+q],li=(tha+d)/2-1.5707963267948966192313216916397514L;
        real P[2][3][2]={{{0}}},pr=1,pi=0;
        for(int n_=0;n_<9;n_++){int pt=n_>nlow;for(int i=0;i<3;i++){const real*c=PQ+(i*9+n_)*12;real a_=c[10],b_=c[11];for(int z=4;z>=0;z--){real t_=a_*lr-b_*li+c[2*z];b_=a_*li+b_*lr+c[2*z+1];a_=t_;}P[pt][i][0]+=pr*a_-pi*b_;P[pt][i][1]+=pr*b_+pi*a_;}real t_=pr*er-pi*ei;pi=pr*ei+pi*er;pr=t_;}
        for(int pt=0;pt<2;pt++){const real*k_=Xt+5+5*pt;if(k_[0]==0)continue;
        real p0=P[pt][0][0],p_r=P[pt][1][0]/2,p_t=-P[pt][1][1]/2,prr=P[pt][2][0]/4,prt=-P[pt][2][1]/4,w=-(k_[2]*p0+2*k_[1]*p_r),wr=-(k_[3]*p0+3*k_[2]*p_r+2*k_[1]*prr),wt=-(k_[2]*p_t+2*k_[1]*prt),br=-(k_[4]*p0+4*k_[3]*p_r+4*k_[2]*prr)-4*wr+4*w;
        real yt=k_[0]*p_t,yr=k_[1]*p0+k_[0]*p_r;AT(o[0],l)+=yt*tx;AT(o[1],l)+=yr+yt*tr;AT(W[k],l)+=w;AT(o[2],l)+=wr+wt*tr-2*w;AT(o[3],l)+=wt*tx;AT(VS[k],l)+=nu*r2*tx*br;}
      }}}}
  if(far)for(int q=0;q<m;q++){const real*H_=XT+(size_t)q*NXT+15;V nr=set1(nu*rt[17*q]);for(int z=0;z<M2/NV;z++){V P[15];for(int i=0;i<15;i++){for(int l=0;l<NV;l++)AT(P[i],l)=-H_[I4[i]]*E->ET[(z*NV+l)*5+J4[i]];}
    size_t k=(size_t)q*(M2/NV)+z;V w,wr,wx,vs;vort(0,P,GG+k,nr,&w,&wr,&wx,&vs);V*o=F+4*k;o[0]+=P[id(0,1)];o[1]+=P[id(1,0)];W[k]+=w;o[2]+=wr;o[3]+=wx;VS[k]+=vs;}}
  return 1;
}
/* majorants of the fields of one flow on one angular cell */
static void majo(const Env*E,int e,int n,int md,int ir,const Flow*f,int ex,const double*Mx,const double*PA,Geo*gg,double f0[4][KM+1],double*w0,double*v0)
{
  const double nu=.04;const int nxi=E->nxi,nrho=E->nrho;const double*R=E->MR+(((size_t)e*2+md)*nrho+ir)*17,*A=E->MA+((((size_t)e*nxi+n)*2+md)*nrho+ir)*5;V a[5],b[5],g[5];for(int i=0;i<5;i++){a[i]=set1(R[2+i]);b[i]=set1(R[7+i]);g[i]=set1(R[12+i]);}
  geom(1,a,b,g,set1(A[4]),set1(A[0]),set1(A[0]),set1(A[1]),gg);memset(f0,0,sizeof(double)*4*(KM+1));memset(w0,0,sizeof(double)*(KM+1));memset(v0,0,sizeof(double)*(KM+1));
  for(int cc=0;cc<NCM;cc++){if(!f->act[cc])continue;int k=(cc+1)/2;real s=cc?sqrtl(.5L):1;V P[15];P[0]=set1(0.);for(int i=1;i<15;i++)P[i]=set1(f->mj[((((size_t)cc*15+i)*nxi+n)*2+md)*nrho+ir]*s);V w,wr,wx,vs;vort(1,P,gg,set1(nu*R[0]),&w,&wr,&wx,&vs);
    f0[0][k]+=AT(P[id(0,1)],0);f0[1][k]+=AT(P[id(1,0)],0);f0[2][k]+=AT(wr,0);f0[3][k]+=AT(wx,0);w0[k]+=AT(w,0);v0[k]+=AT(vs,0);}
  if(!ex)return;
  double sc=A[2],tx=AT(gg->tx,0),tr=AT(gg->thr,0),r2=R[0],c=E->cr[2*e],hw=E->cr[2*e+1],rr=E->rhoV[ir],rw=(md==0?hw*(rr+1/rr)/2:hw)*(1+1e-12),im=acosh(fmin(fmax(A[2],1.),1e12))*(1+1e-6)+1e-7,Ex=exp(-(c-rw)/2+im/2),La=(fabs(c)+rw+im)/2+1.5708;
  f0[0][0]+=Mx[0]*sc*tx;f0[1][0]+=Mx[1]*sc+Mx[0]*sc*tr;w0[0]+=Mx[2]*sc;f0[2][0]+=(Mx[3]+2*Mx[2])*sc+Mx[2]*sc*tr;f0[3][0]+=Mx[2]*sc*tx;v0[0]+=nu*Mx[4]*sc*tx*r2;
  if(Mx[5]==0&&Mx[10]==0)return;
  double Mp[2][3]={{0}},En=1;for(int n_=0;n_<9;n_++,En*=Ex){int pt=n_>E->nlow;for(int d=0;d<3;d++){double s=0,L=1;for(int j=0;j<6;j++,L*=La)s+=PA[(d*9+n_)*6+j]*L;Mp[pt][d]+=En*s*(1+1e-9);}}
  for(int pt=0;pt<2;pt++){const double*k_=Mx+5+5*pt;if(k_[0]==0)continue;double p0=Mp[pt][0],p1=Mp[pt][1]/2,p2=Mp[pt][2]/4,w=k_[2]*p0+2*k_[1]*p1,wr=k_[3]*p0+3*k_[2]*p1+2*k_[1]*p2,wt=k_[2]*p1+2*k_[1]*p2,br=k_[4]*p0+4*k_[3]*p1+4*k_[2]*p2+4*wr+4*w,yt=k_[0]*p1,yr=k_[1]*p0+k_[0]*p1;f0[0][0]+=yt*tx;f0[1][0]+=yr+yt*tr;w0[0]+=w;f0[2][0]+=wr+wt*tr+2*w;f0[3][0]+=wt*tx;v0[0]+=nu*r2*tx*br;}
  const double*Me=E->ME+(((size_t)n*2+md)*nrho+ir)*5;V P[15];for(int i=0;i<15;i++)P[i]=set1(Mx[15+I4[i]]*Me[J4[i]]);V w_,wr_,wx_,vs_;vort(1,P,gg,set1(nu*r2),&w_,&wr_,&wx_,&vs_);f0[0][0]+=AT(P[id(0,1)],0);f0[1][0]+=AT(P[id(1,0)],0);f0[2][0]+=AT(wr_,0);f0[3][0]+=AT(wx_,0);w0[0]+=AT(w_,0);v0[0]+=AT(vs_,0);
}
/* flow 3: vorticity times a cut-off chi(rho) (values and two derivatives c0, c1, c2 at the nodes of the cell) */
static void cutoff(const Env*E,int e,const real*ch,const Geo*GG,Flow*f)
{
  const real nu=(real)4/100;int m=E->m,M2=E->nxi*m;const real*rt=E->RT+(size_t)e*m*17;
  for(int q=0;q<m;q++){real c0=ch[3*q],c1=ch[3*q+1],c2=ch[3*q+2];if(c0==1&&c1==0&&c2==0)continue;V x0=set1(c0),x1=set1(c1),x2=set1(c2),nr=set1(nu*rt[17*q]),two=set1(2.);
    for(int cc=0;cc<NCM;cc++){if(!f->act[cc])continue;for(int z=0;z<M2/NV;z++){size_t k=(size_t)q*(M2/NV)+z;V*o=f->F+((size_t)cc*4*m*M2)/NV+4*k,*w=f->W+(size_t)cc*m*M2/NV+k,*v=f->VS+(size_t)cc*m*M2/NV+k;
      *v=x0**v+nr*GG[k].tx*(two*x1*o[2]+x2**w+GG[k].A[0]*x1*o[3]);*w*=x0;o[3]*=x0;}}}
}
static int last(const char*act){int L=0;for(int k=0;k<=KM;k++)if(act[k?2*k-1:0]||act[2*k])L=k;return L;}
void rgcert(int m,int nxi,int NE,const real*xg,const real*RT,const real*RH,const real*S2,const real*C2,const real*ET,const real*EA,const real*EL,const real*SA,const real*CA,const double*MR,const double*MA,const double*ME,const double*cr,int nrho,const double*rhoV,int nlow,
  int ng,const long*gi,const void**gd,const real*XT,const real*PQ,const double*MX,const double*PA,
  int nb,int ngc,const long*ci,const void**cd,const real*XTc,const real*PQc,const double*MXc,const double*PAc,int ngm,const long*mi,const void**md_,const real*chi,const double*chm,
  double Om,const double*dOm,int nk,const int*ko,const int*NG,void**Gr,double*er,double*ax,double*axe,double*out,double*fe,const int*fcell,const double*Rend,const double*rl,const double*gw,int KO,const real*LW,double Lam,double Nu,double cv3,double cw3)
/* flow 3 enters as  cv3 (viscous term) + cw3 Theta_x W ; residuals of approximate solutions: 1, 0 ; Riesz representatives in the test norm: eta, -C0 (k > 0) */
/* chi: (NE,m,3) cut-off of the vorticity of flow 3 and its two derivatives in rho ; chm: (NE,2,nrho,3) majorants */
/* Gr[b*nk+i]: (2, NG[i]*m, nxi*m) in single precision, for the steady harmonic (NG[i]*m, nxi*m) in double precision ; er: (nb,nk,NE,nxi) ; ax: (nb,nk,NE*m,4) ; axe: (nb,nk,NE,2) ; out: (nb,KO+1,NE,nxi) ; fe: (nb,nk,2,m,nxi*m) */
{
  const Env EE={m,nxi,nrho,nlow,xg,RT,RH,S2,C2,ET,EA,EL,SA,CA,MR,MA,ME,rhoV,cr},*E=&EE;const int M2=nxi*m;const size_t ST=(size_t)4*m*M2/NV,SW=(size_t)m*M2/NV;const double nu=.04;GT*TA=tables_(m,nxi,ng,gd),*TX=tables_(m,nxi,nb*ngc,cd),*TY=tables_(m,nxi,nb*ngm,md_);
  #pragma omp parallel
  {
  Flow A,X,Y;falloc(E,&A);falloc(E,&X);falloc(E,&Y);Geo*GG=aligned_alloc(64,sizeof(Geo)*(size_t)m*M2/NV);real*tmp=aligned_alloc(64,sizeof(real)*15*(size_t)m*M2),*rv=malloc(sizeof(real)*m*128);
  double*mA=malloc(sizeof(double)*(size_t)nxi*2*nrho*(5*(KM+1)));
  #pragma omp for schedule(dynamic,1)
  for(int e=0;e<NE;e++)
  {
    const real*rt=RT+(size_t)e*m*17;double r_=rl[e];geocell(E,e,GG);memset(A.act,0,64);splines(E,e,ng,gi,gd,TA,GG,&A,tmp,rv);int exA=explicit0(E,e,XT+(size_t)e*m*NXT,PQ,GG,&A);int L1=last(A.act);
    for(int b=0;b<nb;b++)
    {
      memset(X.act,0,64);memset(Y.act,0,64);splines(E,e,ngc,ci+(size_t)b*ngc*4,cd+(size_t)b*ngc*53,TX+(size_t)b*ngc,GG,&X,tmp,rv);int exX=explicit0(E,e,XTc+((size_t)b*NE+e)*m*NXT,PQc+(size_t)b*4*9*12,GG,&X);splines(E,e,ngm,mi+(size_t)b*ngm*4,md_+(size_t)b*ngm*53,TY+(size_t)b*ngm,GG,&Y,tmp,rv);cutoff(E,e,chi+(size_t)e*m*3,GG,&Y);
      int L2=last(X.act),L3=last(Y.act);V rh=set1(sqrtl(.5L));
      #define CX(fl,A_,St,l,ix,re,im) {int L_=l>=0?l:-l;if(L_==0){re=(fl).act[0]?(A_)[ix]:set1(0.);im=set1(0.);}else{re=(fl).act[2*L_-1]?(A_)[(size_t)(2*L_-1)*(St)+ix]*rh:set1(0.);im=(fl).act[2*L_]?(A_)[(size_t)(2*L_)*(St)+ix]*rh:set1(0.);if(l>0)im=-im;}}
      for(int i=0;i<nk;i++)
      {
        int k=ko[i];double*er_=er+(((size_t)b*nk+i)*NE+e)*nxi;for(int n=0;n<nxi;n++)er_[n]=0;double*ax_=ax+(((size_t)b*nk+i)*NE+e)*m*4;memset(ax_,0,sizeof(double)*m*4);double*axe_=axe+(((size_t)b*nk+i)*NE+e)*2;axe_[0]=axe_[1]=0;
        if((r_>=Rend[k]*(1-1e-12)&&k>0)||e>=NG[i])continue;float*G=Gr[(size_t)b*nk+i];double*G0=Gr[(size_t)b*nk+i];
        for(size_t z=0;z<SW;z++)
        {
          V sr=set1(0.),si=set1(0.);
          for(int l=-L1;l<=L1;l++){int h=k-l;if(h>L2||h<-L2)continue;V ar,ai,br,bi,cr_,ci_,dr,di;
            CX(A,A.F,ST,l,4*z,ar,ai);CX(X,X.F,ST,h,4*z+2,br,bi);CX(A,A.F,ST,l,4*z+1,cr_,ci_);CX(X,X.F,ST,h,4*z+3,dr,di);sr+=ar*br-ai*bi-cr_*dr+ci_*di;si+=ar*bi+ai*br-cr_*di-ci_*dr;
            CX(X,X.F,ST,h,4*z,ar,ai);CX(A,A.F,ST,l,4*z+2,br,bi);CX(X,X.F,ST,h,4*z+1,cr_,ci_);CX(A,A.F,ST,l,4*z+3,dr,di);sr+=ar*br-ai*bi-cr_*dr+ci_*di;si+=ar*bi+ai*br-cr_*di-ci_*dr;}
          int q=z/(M2/NV);real r2=rt[17*q];sr*=set1(r2);si*=set1(r2);V vr,vi,wr,wi;
          if(k<=L2){CX(X,X.VS,SW,k,z,vr,vi);sr-=vr;si-=vi;CX(X,X.W,SW,k,z,wr,wi);V o=GG[z].tx*set1(k*Om);sr-=o*wi;si+=o*wr;}
          if(k<=L3){CX(Y,Y.VS,SW,k,z,vr,vi);sr+=set1(cv3)*vr;si+=set1(cv3)*vi;if(cw3!=0&&k){CX(Y,Y.W,SW,k,z,wr,wi);V o=GG[z].tx*set1(cw3);sr+=o*wr;si+=o*wi;}}
          if(k&&k<=L1){CX(A,A.W,SW,k,z,wr,wi);V o=GG[z].tx*set1(k*dOm[b]);sr-=o*wi;si+=o*wr;}
          for(int s=0;s<NV;s++){size_t j=((size_t)e*m)*M2+z*NV+s;if(k==0)G0[j]=AT(sr,s);else{G[j]=AT(sr,s);G[(size_t)NG[i]*m*M2+j]=AT(si,s);}}
        }
        for(int q=0;q<m;q++)for(int sd=0;sd<2;sd++)
        {
          double a_=0,b_=0,r2=rt[17*q];
          #define EDGE(fl,A_,St,l,of,re,im) {double r1_=0,r2_=0;for(int s_=0;s_<m;s_++){size_t j_=(sd?(size_t)(nxi-1)*m:0)+s_,z_=(size_t)q*(M2/NV)+j_/NV;int p_=j_%NV;(void)p_;V u_,v_;if(of<0){CX(fl,A_,St,l,z_,u_,v_);}else{CX(fl,A_,St,l,4*z_+of,u_,v_);}double w_=LW[sd*m+s_];r1_+=w_*AT(u_,p_);r2_+=w_*AT(v_,p_);}re=r1_;im=r2_;}
          double p,t,u,v,w,y;
          if(k%2==0){if(k<=L2){EDGE(X,X.W,SW,k,-1,p,t);a_-=nu*r2*p;b_-=nu*r2*t;}if(k<=L3){EDGE(Y,Y.W,SW,k,-1,p,t);a_+=cv3*nu*r2*p;b_+=cv3*nu*r2*t;}}
          else{double tx=0;for(int s=0;s<m;s++){size_t j=(sd?(size_t)(nxi-1)*m:0)+s,z=(size_t)q*(M2/NV)+j/NV;tx+=LW[sd*m+s]*AT(GG[z].tx,j%NV);}
            if(k<=L2){EDGE(X,X.F,ST,k,3,p,t);a_-=r2*nu*p/tx;b_-=r2*nu*t/tx;}if(k<=L3){EDGE(Y,Y.F,ST,k,3,p,t);a_+=cv3*r2*nu*p/tx;b_+=cv3*r2*nu*t/tx;}
            for(int l=-L1;l<=L1;l++){int h=k-l;if(h>L2||h<-L2)continue;if(l%2==0){EDGE(A,A.W,SW,l,-1,p,t);EDGE(X,X.F,ST,h,1,u,v);a_-=r2*(p*u-t*v);b_-=r2*(p*v+t*u);}else{EDGE(X,X.W,SW,h,-1,w,y);EDGE(A,A.F,ST,l,1,u,v);a_-=r2*(w*u-y*v);b_-=r2*(w*v+y*u);}}}
          ax_[4*q+2*sd]=a_;ax_[4*q+2*sd+1]=b_;
        }
      }
      /* majorants */
      for(int n=0;n<nxi;n++)
      {
        double best[2][64],G1[64],bx[2][64],gx[64],bf[2][64],F1[64];for(int i=0;i<64;i++){best[0][i]=best[1][i]=G1[i]=bx[0][i]=bx[1][i]=gx[i]=bf[0][i]=bf[1][i]=F1[i]=1e300;}
        for(int md=0;md<2;md++)for(int ir=0;ir<nrho;ir++)
        {
          Geo gg;double f1[4][KM+1],w1[KM+1],f2[4][KM+1],w2[KM+1],v2[KM+1],f3[4][KM+1],w3[KM+1],v3[KM+1];double*sv=mA+(((size_t)n*2+md)*nrho+ir)*5*(KM+1);const double*R=MR+(((size_t)e*2+md)*nrho+ir)*17,*Ar=MA+((((size_t)e*nxi+n)*2+md)*nrho+ir)*5;size_t im=((size_t)e*2+md)*nrho+ir;
          if(b==0){double v1[KM+1];majo(E,e,n,md,ir,&A,exA,MX+im*NXT,PA,&gg,f1,w1,v1);memcpy(sv,f1,sizeof f1);memcpy(sv+4*(KM+1),w1,sizeof w1);}else{memcpy(f1,sv,sizeof f1);memcpy(w1,sv+4*(KM+1),sizeof w1);}
          majo(E,e,n,md,ir,&X,exX,MXc+((size_t)b*NE*2*nrho+im)*NXT,PAc+(size_t)b*4*9*6,&gg,f2,w2,v2);majo(E,e,n,md,ir,&Y,0,MX,PA,&gg,f3,w3,v3);const double*cm=chm+(((size_t)e*2+md)*nrho+ir)*3;for(int k=0;k<=KM;k++){v3[k]=cm[0]*v3[k]+nu*R[0]*AT(gg.tx,0)*(2*cm[1]*f3[2][k]+cm[2]*w3[k]+AT(gg.A[0],0)*cm[1]*f3[3][k]);w3[k]*=cm[0];f3[3][k]*=cm[0];}
          double rr=rhoV[ir],tm=2*pow(rr,-(m-1))/(rr-1),tx=AT(gg.tx,0),T0=Ar[1],ht=AT(gg.ht,0);
          for(int i=0;i<nk;i++){int k=ko[i];double s=0;for(int l=-L1;l<=L1;l++){int h=abs(k-l),L=abs(l);if(h>L2)continue;s+=f1[0][L]*f2[2][h]+f1[1][L]*f2[3][h]+f2[0][h]*f1[2][L]+f2[1][h]*f1[3][L];}s*=R[0];if(k<=L2)s+=k*Om*tx*w2[k]+v2[k];if(k<=L3)s+=fabs(cv3)*v3[k]+(k?fabs(cw3)*tx*w3[k]:0);if(k<=L1)s+=k*fabs(dOm[b])*tx*w1[k];if(s*tm<best[md][i])best[md][i]=s*tm;if(ir==0&&s<G1[i])G1[i]=s;
            if(n==0||n==nxi-1){double t=0;if(k%2==0)t=nu*((k<=L2?w2[k]:0)+(k<=L3?w3[k]:0));else{t=nu*T0*((k<=L2?f2[3][k]:0)+(k<=L3?f3[3][k]:0));for(int l=-L1;l<=L1;l++){int h=abs(k-l),L=abs(l);if(h>L2)continue;t+=l%2==0?w1[L]*f2[1][h]:w2[h]*f1[1][L];}}t*=R[0];if(t*tm<bx[md][i])bx[md][i]=t*tm;if(ir==0&&t<gx[i])gx[i]=t;}}
          for(int k=1;k<=L1+L2&&k<=KO;k++){double s=0;for(int l=-L1;l<=L1;l++){int h=abs(k-l),L=abs(l);if(h>L2)continue;s+=(T0*f1[0][L]+f1[1][L]+ht*f1[0][L])*w2[h]+(T0*f2[0][h]+f2[1][h]+ht*f2[0][h])*w1[L];}s*=R[0];if(s*tm<bf[md][k])bf[md][k]=s*tm;if(s<F1[k])F1[k]=s;}
        }
        for(int i=0;i<nk;i++){int k=ko[i];if((r_>=Rend[k]*(1-1e-12)&&k>0)||e>=NG[i])continue;er[(((size_t)b*nk+i)*NE+e)*nxi+n]=2*(best[0][i]+best[1][i])+Nu*UR*G1[i];if(n==0||n==nxi-1)axe[(((size_t)b*nk+i)*NE+e)*2+(n>0)]=(1+Lam)*bx[0][i]+Lam*(1+Lam)*bx[1][i]+Lam*Lam*Nu*UR*gx[i];}
        for(int k=1;k<=KO;k++)
        {
          double*o=out+(((size_t)b*(KO+1)+k)*NE+e)*nxi+n;*o=0;if(r_<(k<=KM?Rend[k]:1.)*(1-1e-12)||k>L1+L2)continue;int fc=-1;for(int i=0;i<nk;i++)if(ko[i]==k&&fcell[i]==e)fc=i;double S=0;
          for(int q=0;q<m;q++)for(int z0=0;z0<(m+NV-1)/NV+1;z0++)
          {
            size_t j0=(size_t)n*m,za=j0/NV+z0,z=(size_t)q*(M2/NV)+za;if(za*NV>=j0+m)break;V t=set1(1.)/GG[z].tx,h_=GG[z].ht,a_r=set1(0.),a_i=a_r,b_r=a_r,b_i=a_r;
            for(int l=-L1;l<=L1;l++){int h=k-l;if(h>L2||h<-L2)continue;V p,pi,q_,qi,w,wi;
              CX(A,A.F,ST,l,4*z,p,pi);CX(A,A.F,ST,l,4*z+1,q_,qi);CX(X,X.W,SW,h,z,w,wi);{V ur=t*p,ui=t*pi,vr=q_-h_*p,vi=qi-h_*pi;a_r+=ur*w-ui*wi;a_i+=ur*wi+ui*w;b_r+=vr*w-vi*wi;b_i+=vr*wi+vi*w;}
              CX(X,X.F,ST,h,4*z,p,pi);CX(X,X.F,ST,h,4*z+1,q_,qi);CX(A,A.W,SW,l,z,w,wi);{V ur=t*p,ui=t*pi,vr=q_-h_*p,vi=qi-h_*pi;a_r+=ur*w-ui*wi;a_i+=ur*wi+ui*w;b_r+=vr*w-vi*wi;b_i+=vr*wi+vi*w;}}
            double r2=rt[17*q];for(int s=0;s<NV;s++){size_t j=za*NV+s;if(j<j0||j>=j0+m)continue;double ar=r2*AT(a_r,s),ai=r2*AT(a_i,s),br=r2*AT(b_r,s),bi=r2*AT(b_i,s);S+=gw[q]*gw[j-j0]*(ar*ar+ai*ai+br*br+bi*bi);if(fc>=0){double*fe_=fe+(((size_t)b*nk+fc)*2*m+q)*M2;fe_[j]=ar*AT(GG[z].tx,s);fe_[(size_t)m*M2+j]=ai*AT(GG[z].tx,s);}}
          }
          double mean=sqrt(S/4)+2*(bf[0][k]+bf[1][k])+Nu*UR*F1[k];*o=mean*mean;
        }
      }
    }
  }
  ffree(&A);ffree(&X);ffree(&Y);free(GG);free(tmp);free(rv);free(mA);
  }
  tfree(TA,ng);tfree(TX,nb*ngc);tfree(TY,nb*ngm);
}
