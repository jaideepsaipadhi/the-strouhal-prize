/* 916: distance between the orbit of 914 and the polynomials that replace it on the cells of condition (A).
   For one strip x0 < rho < x1 and its cells th[n] < theta < th[n+1]: seven fields
     0: Psi_r/r = psi_rho/r^2 , 1: Psi_theta/r^2 , 2: Psi_rr , 3: (Psi_theta/r)_r , 4: Psi_thth/r^2 + Psi_r/r , 5: r W_r , 6: r W_theta    (W = - Laplace Psi ; index of a time component as in rg.c)
   In the coordinates (rho,x) of the splines the cell n is covered by pieces: (radial cell e of the master mesh) x (part of an angular master cell that lies in the cell n for some rho).  On a piece all functions are analytic.
   They are computed at m x m Gauss nodes of the piece (formulas of rg.c) and compared with the polynomials.
   Output per cell and field: err = largest value at the nodes of  sum_k |difference in harmonic k| (time maximum) ; eint[d] = bound of the distance of the difference from polynomials of degree d (majorants on complex neighbourhoods, as in rg.c).
   Then  sup |difference| <= K(d,m)^2 err + (1+K(d,m)^2) eint[d] . */
#include "../a908/rg.c"
#define NFD 7
/* values of the p+1 B-splines of degree p on the knots t (open, cell j: t[j]..t[j+1]) at x */
static inline void bspl(const double*t,int p,int j,double x,double*N){double l[16],r[16];N[0]=1;for(int d=1;d<=p;d++){l[d]=x-t[j+1-d];r[d]=t[j+d]-x;double s=0;for(int q=0;q<d;q++){double v=N[q]/(r[q+1]+l[d-q]);N[q]=s+r[q+1]*v;s=l[d-q]*v;}N[d]=s;}}
typedef struct {double a,b;int n,c;} Pc;                                     /* piece [a,b] of the master cell n, belongs to the cell c */
void fablock(int m,int nxi,int NE,int ng,const long*gi,const void**gd,const double*RT,const double*XT,const double*RH,const double*PQ,const double*MX,const double*MP,const double*ME,
  int nrho,const double*rhoV,const double*MR,const double*MA,int nlow,const double*kn,const double*sn,
  double x0,double x1,int nc,const double*th,int nF,const double*cf,double*err,double*eint,double*amp,int nd,const int*dd)
/* cf: (nc,NFD,NC,nF,nF) Legendre coefficients ; err, amp: (nc,NFD) ; eint: (nc,NFD,nd) ; kn: (NE+1) edges ; sn: (m) nodes on [-1,1] ; m <= 16 */
{
  const int NC=2*KM+1;const double S2_=1.4142135623730951;
  #pragma omp parallel
  {
  double*er_=calloc((size_t)nc*NFD,8),*ei_=calloc((size_t)nc*NFD*nd,8),*am_=calloc((size_t)nc*NFD,8),*mj=malloc(sizeof(double)*(size_t)NC*15*nxi*2*nrho),*row=malloc(sizeof(double)*(size_t)ng*NC*15*m*128),*Cq=malloc(sizeof(double)*(size_t)nc*m*NFD*NC*nF),*mf=malloc(sizeof(double)*(size_t)nxi*2*nrho*NFD);
  Pc*pc=malloc(sizeof(Pc)*(size_t)(nc*(nxi+2)+4));char act[64];
  #pragma omp for schedule(dynamic,1)
  for(int e=0;e<NE;e++)
  {
    const double*rt=RT+(size_t)e*m*17;double rq[16];for(int q=0;q<m;q++)rq[q]=.5*(kn[e]+kn[e+1])+.5*(kn[e+1]-kn[e])*sn[q];
    memset(act,0,64);for(int ig=0;ig<ng;ig++){const void**D=gd+53*ig;const int*comp=(const int*)D[0];if(((const int*)D[1])[e]<0)continue;for(int ic=0;ic<gi[4*ig];ic++)act[comp[ic]]=1;}act[0]=1;
    const int far=XT[((size_t)e*m+m-1)*NXT+5]>0||XT[((size_t)e*m+m-1)*NXT+10]>0;
    /* contraction of the splines in rho ; majorants on the master cells */
    memset(mj,0,sizeof(double)*(size_t)NC*15*nxi*2*nrho);
    for(int ig=0;ig<ng;ig++)
    {
      const long*G=gi+4*ig;int NX=G[2];const void**D=gd+53*ig;const int*jx=(const int*)D[37],*comp=(const int*)D[0],*i0=(const int*)D[1];int i00=i0[e];if(i00<0)continue;
      for(int ic=0;ic<G[0];ic++){int cc=comp[ic];
        for(int a=0;a<=3;a++)for(int b=0;b<=3-a;b++){if(a+b==0)continue;
          int f=id(a,b),na=P1-a,nbb=P1-b,NXb=NX-b,NRa=G[1]-a;const double*c=(const double*)D[2+f]+(size_t)ic*NRa*NXb+(size_t)i00*NXb,*BR=(const double*)D[17+a]+(size_t)e*m*na,*XR=(const double*)D[22+a]+(size_t)e*P1*na;double fac=1;for(int i=2;i<=a;i++)fac/=i;for(int i=2;i<=b;i++)fac/=i;
          for(int q=0;q<m;q++){double*r=row+((((size_t)ig*NC+cc)*15+f)*m+q)*128;for(int j=0;j<NXb;j++)r[j]=0;for(int i=0;i<na;i++){double w=fac*BR[q*na+i];const double*ci=c+(size_t)i*NXb;for(int j=0;j<NXb;j++)r[j]+=w*ci[j];}}
          double t1[P1][128];memset(t1,0,sizeof t1);for(int p=0;p<P1;p++)for(int i=0;i<na;i++){double w=XR[p*na+i];const double*ci=c+(size_t)i*NXb;for(int j=0;j<NXb;j++)t1[p][j]+=w*ci[j];}
          for(int n=0;n<nxi;n++)
          {
            const double*X=(const double*)D[32+b]+(size_t)n*P1*nbb;const int n_=jx[n];double cp[P1]={0},cq[P1]={0};for(int p=0;p<P1-a;p++)for(int q=0;q<nbb;q++){double v=0;for(int j=0;j<nbb;j++)v+=X[q*nbb+j]*t1[p][n_+j];v=fabs(v);cp[p]+=v;cq[q]+=v;}
            for(int ir=0;ir<nrho;ir++){double s1=0,s2=0,w=1;for(int p=0;p<P1;p++,w*=rhoV[ir]){double w_=.5*(w+1/w);s1+=cp[p]*w_;s2+=cq[p]*w_;}mj[((((size_t)cc*15+f)*nxi+n)*2+0)*nrho+ir]+=fac*s1*(1+1e-10);mj[((((size_t)cc*15+f)*nxi+n)*2+1)*nrho+ir]+=fac*s2*(1+1e-10);}
          }
        }}
    }
    /* polynomials at the radii of the nodes */
    for(int n=0;n<nc;n++)for(int q=0;q<m;q++){double y1=(2*rq[q]-x0-x1)/(x1-x0),L1[32];L1[0]=1;L1[1]=y1;for(int i=2;i<nF;i++)L1[i]=((2*i-1)*y1*L1[i-1]-(i-1)*L1[i-2])/i;
      const double*c=cf+(size_t)n*NFD*NC*nF*nF;double*o=Cq+((size_t)n*m+q)*NFD*NC*nF;for(int k=0;k<NFD*NC;k++)for(int j=0;j<nF;j++){double v=0;for(int i=0;i<nF;i++)v+=c[((size_t)k*nF+i)*nF+j]*L1[i];o[k*nF+j]=v;}}
    /* pieces: x-range of each angular knot for the radii of this radial cell (the edges kn are included by the first-order margin) */
    double Xl[nc+1],Xh[nc+1];
    for(int n=0;n<=nc;n++){Xl[n]=1;Xh[n]=0;double sv[3];for(int w=0;w<3;w++){int q=w==0?0:w==1?m-1:m/2;const double*R=rt+17*q;double t=th[n],x;if(t<=0)x=0;else if(t>=3.141592653589793-1e-13)x=1;else{double lo=0,hi=1;x=.5;for(int it=0;it<200;it++){double F=R[2]*x+R[7]*sinh(R[12]*x)-t;if(F>0)hi=x;else lo=x;double dx=F/(R[2]+R[7]*R[12]*cosh(R[12]*x)),y=x-dx;if(!(y>lo&&y<hi))y=.5*(lo+hi);if(fabs(y-x)<1e-15){x=y;break;}x=y;}}sv[w]=x;}
      double a=fmin(sv[0],sv[1]),b=fmax(sv[0],sv[1]),d=.2*(b-a)+1e-12;Xl[n]=fmax(0,a-d);Xh[n]=fmin(1,b+d);if(th[n]<=0)Xl[n]=Xh[n]=0;if(th[n]>=3.141592653589793-1e-13)Xl[n]=Xh[n]=1;}
    int np=0;for(int n=0;n<nc;n++){double a=Xl[n],b=Xh[n+1];int n0=(int)floor(a*nxi+1e-9),n1=(int)ceil(b*nxi-1e-9)-1;if(n1>=nxi)n1=nxi-1;for(int k=n0;k<=n1;k++){double u=fmax(a,(double)k/nxi),v=fmin(b,(double)(k+1)/nxi);if(v-u<1e-13)continue;pc[np].a=u;pc[np].b=v;pc[np].n=k;pc[np].c=n;np++;}}
    /* majorants of the fields on the master cells */
    for(int nn=0;nn<nxi;nn++)for(int md=0;md<2;md++)for(int ir=0;ir<nrho;ir++)
    {
      double*s=mf+(((size_t)nn*2+md)*nrho+ir)*NFD;const double*R=MR+(((size_t)e*2+md)*nrho+ir)*17,*A=MA+((((size_t)e*nxi+nn)*2+md)*nrho+ir)*5;for(int f=0;f<NFD;f++)s[f]=0;if(R[0]>=1e29||A[1]>=1e29){for(int f=0;f<NFD;f++)s[f]=1e300;continue;}
      V a[5],b[5],g[5];for(int i=0;i<5;i++){a[i]=set1(R[2+i]);b[i]=set1(R[7+i]);g[i]=set1(R[12+i]);}
      Geo gg;geom(1,a,b,g,set1(A[4]),set1(A[0]),set1(A[0]),set1(A[1]),&gg);double t=A[1],tr=AT(gg.thr,0),txx=R[7]*R[12]*R[12]*A[0],trx=R[3]+(R[8]*R[12]+R[7]*R[13]+R[7]*R[12]*R[13]*A[4])*A[0],r2=R[0];
      const double*Mx=MX+(((size_t)e*2+md)*nrho+ir)*NXT,*Mq=MP+((((size_t)e*nxi+nn)*2+md)*nrho+ir)*6,*Me=ME+(((size_t)nn*2+md)*nrho+ir)*5;
      for(int cc=0;cc<NC;cc++){if(!act[cc])continue;double fc=cc?S2_:1;V P[15];for(int f=0;f<15;f++){double v=I4[f]+J4[f]<=3&&f?mj[((((size_t)cc*15+f)*nxi+nn)*2+md)*nrho+ir]:0;if(cc==0&&far&&f)v+=Mx[15+I4[f]]*Me[J4[f]];P[f]=set1(v);}V w_,wr_,wx_,vs_;vort(1,P,&gg,set1(0.),&w_,&wr_,&wx_,&vs_);
        double px=AT(P[id(0,1)],0),pxx=2*AT(P[id(0,2)],0),prx=AT(P[id(1,1)],0),pt=t*px,pr=AT(P[id(1,0)],0)+tr*pt,ptt=t*t*pxx+t*t*t*txx*px,prt=t*prx+tr*t*t*pxx+(tr*t*t*t*txx+t*t*trx)*px,w=AT(w_,0),prr=w+ptt,Wt=t*AT(wx_,0),Wr=AT(wr_,0)+tr*Wt;
        s[0]+=fc*r2*pr;s[1]+=fc*r2*pt;s[2]+=fc*r2*(prr+pr);s[3]+=fc*r2*(prt+pt);s[4]+=fc*r2*(ptt+pr);s[5]+=fc*r2*Wr;s[6]+=fc*r2*Wt;}
      double sc=A[2],pr=Mx[1]*sc,pt=Mx[0]*sc,ptt=pt,prt=pr,w=Mx[2]*sc,wr=(Mx[3]+2*Mx[2])*sc,wt=Mx[2]*sc;
      if(far)for(int pp=0;pp<2;pp++){const double*k_=Mx+5+5*pp,*Mp=Mq+3*pp;if(k_[0]==0)continue;double p0=Mp[0],p1=Mp[1]/2,p2=Mp[2]/4,w0=k_[2]*p0+2*k_[1]*p1;pr+=k_[1]*p0+k_[0]*p1;pt+=k_[0]*p1;ptt+=k_[0]*p2;prt+=k_[1]*p1+k_[0]*p2;w+=w0;wr+=k_[3]*p0+3*k_[2]*p1+2*k_[1]*p2+2*w0;wt+=k_[2]*p1+2*k_[1]*p2;}
      double prr=w+ptt;s[0]+=r2*pr;s[1]+=r2*pt;s[2]+=r2*(prr+pr);s[3]+=r2*(prt+pt);s[4]+=r2*(ptt+pr);s[5]+=r2*wr;s[6]+=r2*wt;
    }
    /* the pieces */
    for(int ip=0;ip<np;ip++)
    {
      const Pc*p=pc+ip;const int nn=p->n,n=p->c;double xn[16];for(int s=0;s<16;s++)xn[s]=.5*(p->a+p->b)+.5*(p->b-p->a)*sn[s<m?s:m-1];
      V Fv[NFD][NC][2];double*fe=(double*)Fv;(void)fe;double Nb[16][4][16][16] __attribute__((aligned(64)));                              /* [file][b][spline][node] */
      for(int ig=0;ig<ng;ig++){const void**D=gd+53*ig;if(((const int*)D[1])[e]<0)continue;int NX=gi[4*ig+2],ncell=NX-11;double tk[160];for(int i=0;i<NX+12;i++){int v=i-11;v=v<0?0:v>ncell?ncell:v;tk[i]=(double)v/ncell;}int jc=((const int*)D[37])[nn];
        for(int b=0;b<4;b++)for(int s=0;s<16;s++){double N[16];bspl(tk+b,11-b,jc+11-b,xn[s],N);for(int j=0;j<12-b;j++)Nb[ig][b][j][s]=N[j];}}
      double mxe[NFD]={0},mxa[NFD]={0};
      for(int q=0;q<m;q++)
      {
        const double*R=rt+17*q,*Xt=XT+((size_t)e*m+q)*NXT;const double r2=R[0];V a[5],b[5],g[5];for(int i=0;i<5;i++){a[i]=set1(R[2+i]);b[i]=set1(R[7+i]);g[i]=set1(R[12+i]);}
        memset(Fv,0,sizeof Fv);
        for(int h=0;h<2;h++)
        {
          V x,S0,H0;Geo Ge;for(int s=0;s<8;s++){double u=R[12]*xn[8*h+s],E=exp(u);AT(x,s)=xn[8*h+s];AT(S0,s)=fabs(u)<1e-3?u*(1+u*u/6*(1+u*u/20)):(E-1/E)/2;AT(H0,s)=(E+1/E)/2;}
          geom(0,a,b,g,x,S0,H0,set1(0.),&Ge);V t=set1(1.)/Ge.tx,txx=b[0]*g[0]*g[0]*S0,trx=a[1]+(b[1]*g[0]+b[0]*g[1])*H0+b[0]*g[0]*g[1]*x*S0,V2=set1(r2);
          for(int cc=0;cc<NC;cc++)
          {
            if(!act[cc])continue;V P[15];for(int f=0;f<15;f++)P[f]=set1(0.);
            for(int ig=0;ig<ng;ig++){const void**D=gd+53*ig;const int*comp=(const int*)D[0];if(((const int*)D[1])[e]<0)continue;int has=0;for(int ic=0;ic<gi[4*ig];ic++)if(comp[ic]==cc)has=1;if(!has)continue;int jc=((const int*)D[37])[nn];
              for(int f=1;f<10;f++){int b_=J4[f];const double*r=row+((((size_t)ig*NC+cc)*15+f)*m+q)*128+jc;V v=set1(0.);for(int j=0;j<12-b_;j++)v+=set1(r[j])*_mm512_load_pd(&Nb[ig][b_][j][8*h]);P[f]+=v;}}
            if(cc==0&&far){const double*H_=Xt+15;V E0=set1(1.)-x;for(int f=1;f<10;f++){if(J4[f]>1)continue;P[f]-=set1(H_[I4[f]])*(J4[f]?set1(-1.):E0);}}
            V w,wr,wx,vs;vort(0,P,&Ge,set1(0.),&w,&wr,&wx,&vs);
            V px=P[id(0,1)],pxx=set1(2.)*P[id(0,2)],prx=P[id(1,1)],pt=t*px,pr=P[id(1,0)]-Ge.thr*pt,ptt=t*t*pxx-t*t*t*txx*px,prt=t*prx-Ge.thr*t*t*pxx+(Ge.thr*t*t*t*txx-t*t*trx)*px,prr=-(w+ptt),Wt=t*wx,Wr=wr-Ge.thr*Wt;          /* wr = d_rho(r^2 omega)|_x - 2 r^2 omega */
            Fv[0][cc][h]=V2*pr;Fv[1][cc][h]=V2*pt;Fv[2][cc][h]=V2*(prr-pr);Fv[3][cc][h]=V2*(prt-pt);Fv[4][cc][h]=V2*(ptt+pr);Fv[5][cc][h]=V2*Wr;Fv[6][cc][h]=V2*Wt;
          }
          for(int l=0;l<8;l++){double T_=AT(Ge.th,l),si=sin(T_),co=cos(T_),pr=Xt[1]*si,pt=Xt[0]*co,ptt=-Xt[0]*si,prt=Xt[1]*co,w=Xt[2]*si,wr=(Xt[3]-2*Xt[2])*si,wt=Xt[2]*co;
            if(far){double er=Xt[NXT-1]*cos(T_/2),ei=-Xt[NXT-1]*sin(T_/2),lr=RH[(size_t)e*m+q],li=T_/2-1.5707963267948966,Pp[2][3][2]={{{0}}},qr=1,qi=0;
              for(int n_=0;n_<9;n_++){int pp=n_>nlow;for(int i=0;i<3;i++){const double*c=PQ+(i*9+n_)*12;double a_=c[10],b_=c[11];for(int k=4;k>=0;k--){double t_=a_*lr-b_*li+c[2*k];b_=a_*li+b_*lr+c[2*k+1];a_=t_;}Pp[pp][i][0]+=qr*a_-qi*b_;Pp[pp][i][1]+=qr*b_+qi*a_;}double t_=qr*er-qi*ei;qi=qr*ei+qi*er;qr=t_;}
              for(int pp=0;pp<2;pp++){const double*k_=Xt+5+5*pp;if(k_[0]==0)continue;double p0=Pp[pp][0][0],p_r=Pp[pp][1][0]/2,p_t=-Pp[pp][1][1]/2,qrr=Pp[pp][2][0]/4,qrt=-Pp[pp][2][1]/4,w_=-(k_[2]*p0+2*k_[1]*p_r),wr_=-(k_[3]*p0+3*k_[2]*p_r+2*k_[1]*qrr),wt_=-(k_[2]*p_t+2*k_[1]*qrt);
                pr+=k_[1]*p0+k_[0]*p_r;pt+=k_[0]*p_t;ptt+=-k_[0]*qrr;prt+=k_[1]*p_t+k_[0]*qrt;w+=w_;wr+=wr_-2*w_;wt+=wt_;}}
            double prr=-(w+ptt);AT(Fv[0][0][h],l)+=r2*pr;AT(Fv[1][0][h],l)+=r2*pt;AT(Fv[2][0][h],l)+=r2*(prr-pr);AT(Fv[3][0][h],l)+=r2*(prt-pt);AT(Fv[4][0][h],l)+=r2*(ptt+pr);AT(Fv[5][0][h],l)+=r2*wr;AT(Fv[6][0][h],l)+=r2*wt;}
          /* comparison with the polynomials */
          V y=(Ge.th-set1(.5*(th[n]+th[n+1])))*set1(2/(th[n+1]-th[n])),L[32];L[0]=set1(1.);L[1]=y;for(int i=2;i<nF;i++)L[i]=(set1((2*i-1.)/i)*y*L[i-1]-set1((i-1.)/i)*L[i-2]);const double*c=Cq+((size_t)n*m+q)*NFD*NC*nF;
          for(int f=0;f<NFD;f++){V sm=set1(0.),se=sm,h1=sm,h2=sm;for(int cc=0;cc<NC;cc++){const double*u=c+((size_t)f*NC+cc)*nF;V v=set1(0.);if(u[0]!=0||u[1]!=0)for(int j=0;j<nF;j++)v+=set1(u[j])*L[j];V fv=Fv[f][cc][h],d=fv-v;
              if(cc==0){se+=(V)_mm512_abs_pd((__m512d)d);sm+=(V)_mm512_abs_pd((__m512d)fv);}else if(cc%2){h1=d*d;h2=fv*fv;}else{se+=set1(S2_)*(V)_mm512_sqrt_pd((__m512d)(h1+d*d));sm+=set1(S2_)*(V)_mm512_sqrt_pd((__m512d)(h2+fv*fv));}}
            double d=_mm512_reduce_max_pd((__m512d)se);if(d>mxe[f])mxe[f]=d;d=_mm512_reduce_max_pd((__m512d)sm);if(d>mxa[f])mxa[f]=d;}
        }
      }
      for(int f=0;f<NFD;f++){size_t k=(size_t)n*NFD+f;if(mxe[f]>er_[k])er_[k]=mxe[f];if(mxa[f]>am_[k])am_[k]=mxa[f];}
      /* distance from polynomials of degree d: |P_i(z)| <= (1+t+sqrt(2t+t^2))^i for z at the distance t from [-1,1] */
      double ha=.5*(x1-x0),hb=.5*(th[n+1]-th[n]),hm=.5*(kn[e+1]-kn[e]),hx=.5*(p->b-p->a),best[2][NFD][16];for(int f=0;f<NFD;f++)for(int k=0;k<nd;k++)best[0][f][k]=best[1][f][k]=1e300;const double*c=cf+(size_t)n*NFD*NC*nF*nF;
      double ov=0;{const double*R0=rt,*R1=rt+17*(m-1);double a_=R0[2]*p->a+R0[7]*sinh(R0[12]*p->a),b_=R1[2]*p->a+R1[7]*sinh(R1[12]*p->a),c_=R0[2]*p->b+R0[7]*sinh(R0[12]*p->b),d_=R1[2]*p->b+R1[7]*sinh(R1[12]*p->b);ov=fmax(0,fmax(th[n]-fmin(a_,b_),fmax(c_,d_)-th[n+1]))+.2*fmax(fabs(a_-b_),fabs(c_-d_));}
      for(int md=0;md<2;md++)for(int ir=0;ir<nrho;ir++)
      {
        const double*s=mf+(((size_t)nn*2+md)*nrho+ir)*NFD;if(s[0]>=1e299)continue;const double*R=MR+(((size_t)e*2+md)*nrho+ir)*17,*A=MA+((((size_t)e*nxi+nn)*2+md)*nrho+ir)*5;double rr=rhoV[ir],el=.5*(rr-1/rr),tr=R[3]*A[4]+(R[8]+R[7]*R[13]*A[4])*A[0],txm=R[2]+R[7]*R[12]*A[0];
        double t1=(md==0?hm*el:0)/ha+1e-9+fmax(0,fmax(x0-kn[e],kn[e+1]-x1))/ha,t2=(ov+(md==0?tr*hm*el:txm*hx*el))/hb+1e-9,G1=1+t1+sqrt(2*t1+t1*t1),G2=1+t2+sqrt(2*t2+t2*t2),g1[32],g2[32];g1[0]=g2[0]=1;for(int i=1;i<nF;i++){g1[i]=g1[i-1]*G1;g2[i]=g2[i-1]*G2;}
        for(int f=0;f<NFD;f++){double v=0;for(int cc=0;cc<NC;cc++){const double*u=c+((size_t)f*NC+cc)*nF*nF;double q=0;for(int i=0;i<nF;i++){double w=0;for(int j=0;j<nF;j++)w+=fabs(u[i*nF+j])*g2[j];q+=w*g1[i];}v+=(cc?S2_:1)*q;}
          for(int k=0;k<nd;k++){double tot=(s[f]+v)*2*pow(rr,-dd[k])/(rr-1);if(tot<best[md][f][k])best[md][f][k]=tot;}}
      }
      for(int f=0;f<NFD;f++)for(int k=0;k<nd;k++){double v=best[0][f][k]+3.9*best[1][f][k],*o=ei_+((size_t)n*NFD+f)*nd+k;if(v>*o)*o=v;}                  /* 3.9: norm of the truncation of a Chebyshev series at a degree <= 9 */
    }
  }
  #pragma omp critical
  {for(size_t i=0;i<(size_t)nc*NFD*nd;i++)if(ei_[i]>eint[i])eint[i]=ei_[i];for(size_t i=0;i<(size_t)nc*NFD;i++){if(er_[i]>err[i])err[i]=er_[i];if(am_[i]>amp[i])amp[i]=am_[i];}}
  free(er_);free(ei_);free(am_);free(mj);free(row);free(Cq);free(mf);free(pc);
  }
}
