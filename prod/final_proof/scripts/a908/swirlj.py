"""908: (exec'd after the top part of gform.py)  border of the form for net swirl, with the multiplier corrected at the wall.
 With psi = c(t) on the cylinder the field curl(eps D_t psi) slips there, because eps'(1) != 0.  Use  J z = curl( psi - eps D_t psi + h(r) c'(t) ),  h' = eps' theta(r), theta = 1 at r=1 and 0 for r >= RA:
 near the wall this is the multiplier in the gauge psi(wall)=0, further out in the gauge psi(infinity)=0.  Fields without swirl are not affected."""
RA=float(os.environ.get('RA','2'));od=[a for a in range(H) if hk[a]%2==1];nc=len(od);E=np.zeros((nb,nc))
for q,a in enumerate(od): E[a::H,q]=1.
def swirl_functional():
    """rows (NR*nb, nc) of  z -> < L* z , curl(h c_a') >"""
    o=np.zeros((G.NR+PD)*nb*nc).reshape((G.NR+PD)*nb,nc);e1=int(np.searchsorted(rk,RA-1e-9));s=slice(0,e1*NQ);r=G.r[s,0][:,None];th=G.th[s];ct,st=np.cos(th),np.sin(th);b=np.einsum('ikqs,kt->iqst',BF[:,:,s],ph,optimize=True).real;n=b.shape[1]*b.shape[2];b=b.reshape(7,n,NT);R=np.broadcast_to(r,th.shape).ravel()[:,None];c,s_=ct.ravel()[:,None],st.ravel()[:,None]
    pr,pt,hrr,hrt,htt,Wr,Wt=b;px,py=pr*c-pt*s_,pr*s_+pt*c;U,V=py,-px;hxx=c*c*hrr-2*c*s_*hrt+s_*s_*htt;hyy=s_*s_*hrr+2*c*s_*hrt+c*c*htt;hxy=c*s_*(hrr-htt)+(c*c-s_*s_)*hrt;Ux,Uy,Vx,Vy=hxy,hyy,-hxx,-hxy
    x=np.clip((R-1)/(RA-1),0,1);t_=1-x**3*(10-15*x+6*x*x);tp=-30*x**2*(1-x)**2/(RA-1);lr=np.log(R);er=fe.derivative()(lr)/R;err=(fe.derivative(2)(lr)-fe.derivative()(lr))/R**2;h1=er*t_;h2=err*t_+er*tp;hx,hy,lap=h1*c,h1*s_,h2+h1/R
    z=np.zeros((n,NT));N=np.zeros((8,n,NT))      # x,y,xx,xy,yy,t,tx,ty
    N[7]+=-hy;N[3]+=-U*hy;N[4]+=-V*hy;N[1]+=Ux*hy;N[0]+=-Vx*hy;N[6]+=-hx;N[2]+=-U*hx;N[3]+=-V*hx;N[1]+=-Uy*hx;N[0]+=Vy*hx;N[2]+=nu*lap;N[4]+=nu*lap
    c,s_=c[:,0],s_[:,0];Tm=np.zeros((8,8,n));Tm[0,0],Tm[0,1],Tm[1,0],Tm[1,1]=c,-s_,s_,c;Tm[6,6],Tm[6,7],Tm[7,6],Tm[7,7]=c,-s_,s_,c;Tm[5,5]=1;Tm[2,2],Tm[2,3],Tm[2,4]=c*c,-2*c*s_,s_*s_;Tm[4,2],Tm[4,3],Tm[4,4]=s_*s_,2*c*s_,c*c;Tm[3,2],Tm[3,3],Tm[3,4]=c*s_,c*c-s_*s_,-c*s_
    N=np.einsum('ain,ant->int',Tm,N,optimize=True);P=np.zeros((n,8,H,nc))
    for i in range(8):
        T=(T0,T1)[ty[i]]
        for q,a in enumerate(od): P[:,i,:,q]=N[i]@(T*T1[a][None]).T/NT
    Bs=shapes(0,e1);w=(G.dA[s].reshape(e1,NQ,nxi,NQ).transpose(0,2,1,3).reshape(e1,nxi,NQ*NQ)*2);P=P.reshape(e1,NQ,nxi,NQ,8,H,nc).transpose(0,2,1,3,4,5,6).reshape(e1,nxi,NQ*NQ,8,H,nc)
    for e in range(e1):
        for m in range(nxi):
            v=np.einsum('pij,pihq,p->jhq',Bs[e,m],P[e,m],w[e,m],optimize=True).reshape(-1,nc);ix=CI[m];ok=ix>=0;np.add.at(o,ix[ok]+e*nb,v[ok])
    return o[:G.NR*nb]
def border():
    """B (coupling, interior rows), Qcc of the extended form"""
    B=np.zeros((G.NR*nb,nc));Qcc=np.zeros((nc,nc))
    for l,S in FIRST:
        for q in range(PD+1):
            blk=S[:,q*nb:(q+1)*nb];l2=l+q
            if q==0: blk=.5*(blk+blk.T)
            if l2>=2: B[l2*nb:(l2+1)*nb]+=blk.T@E
            else: v=E.T@blk@E;Qcc+=v if q==0 else v+v.T
    if MEAN: return B,Qcc,0*B,0*Qcc
    g=swirl_functional();gc_=E.T@g[:nb]+E.T@g[nb:2*nb];g=g.copy();g[:2*nb]=0;g[-2*nb:]=0;return B+.5*g,Qcc+.5*(gc_+gc_.T),g,gc_
