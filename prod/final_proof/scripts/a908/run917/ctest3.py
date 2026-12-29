# exact form against the cell bounds for given smooth steady fields: uniform stream and jets of width Y
import sys,os;H_='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909';sys.path.insert(0,H_);dr=sys.argv[1];R0,R1=[float(v) for v in sys.argv[2].split(',')];YY=[float(v) for v in sys.argv[3].split(',')];sys.argv=['cellm.py','cells','3','1','x','0/1'];src=open(H_+'/cellm.py').read().split("if os.environ.get('NSLOT0')")[0];__file__=H_+'/x.py';exec(compile(src,'cellm.py','exec'))
import glob,mform;from scipy.special import erf
sd=3;m=4;fs=sorted([f for f in glob.glob(dr+'/c_*.npz') if R0<=float(os.path.basename(f)[2:-4])<R1],key=lambda f:float(os.path.basename(f)[2:-4]))[::int(os.environ.get('EV','1'))];ng=10;gx,gw=leggauss(ng);m_=Modes(0)
def F(Y,rho,th):
    """psi and its derivatives (psi, _rho, _th, _rho rho, _rho th, _th th) for psi = g(y) , y = r sin th"""
    r=np.exp(rho);y=r*np.sin(th);c=r*np.cos(th)
    if Y>1e29: g,g1,g2=y,1+0*y,0*y
    else: g,g1,g2=Y*np.sqrt(np.pi)/2*erf(y/Y),np.exp(-(y/Y)**2),-2*y/Y**2*np.exp(-(y/Y)**2)
    return g,g1*y,g1*c,g2*y*y+g1*y,g2*y*c+g1*c,g2*c*c-g1*y
tot={Y:np.zeros(4) for Y in YY}
for f in fs:
    z=np.load(f);ra,rb,th=float(z['ra']),float(z['rb']),z['th'];h1=np.log(rb/ra);r0=np.log(ra);rh=r0+h1*(gx+1)/2;w1=gw*h1/2;PX=Leg(sd,h1).at(gx);o=[]
    for Y in YY:
        ex=bd=ld=bn=0.;big=0.
        for n in range(len(th)-1):
            ta,tb=th[n],th[n+1];h2=tb-ta;tq=ta+h2*(gx+1)/2;w2=gw*h2/2;PY=Leg(sd,h2).at(gx);rr=np.repeat(np.exp(rh),ng);tt=np.tile(tq,ng);u=F(Y,np.log(rr),tt);U=np.stack([u[3],u[4],u[5],u[1],u[2],u[0]],1);W=np.outer(w1,w2).ravel();bf=base(np.exp(rh),tq).reshape(7,KB+1,-1)
            i=TAB.get(key(ra,ta));val=[]
            for sw in (1,0):
                if i is None or not sw: mform.CELL.update(P=np.zeros((4,1,1)),wt=np.zeros(6),pf=1. if i is None else float(_t[i][4]))
                else: q=_t[i];mform.CELL.update(P=_P[i],box=(np.log(q[0]),np.log(q[1]/q[0]),q[2],q[3]-q[2]),wt=np.zeros(6),pf=float(q[4]),g=(1.,1.),ch=1.)
                C=mform.cform(m_,rr,tt,bf)[:,:,0,:,0];val.append(np.einsum('p,pf,pfg,pg',W,U,C,U))
            D=[]
            for x in (r0,r0+h1):
                g=F(Y,x,tq);D+=[PY@(w2*g[0]),PY@(w2*g[1])]
            for t in (ta,tb):
                g=F(Y,rh,t);D+=[PX@(w1*g[0]),PX@(w1*g[2])]
            D.append(np.array([F(Y,x,t)[0] for x in (r0,r0+h1) for t in (ta,tb)]));D=np.concatenate(D);c=C_=z['c'][n];b=D@(z['c'][n]@D)+D@(z['cl'][n]@D);ex+=val[0];bd+=b;ld+=val[1]
        o.append('Y=%.0e exact %.4e bound %.4e reserve %.4e |'%(Y,ex,bd,ld));tot[Y]+=np.array([ex,bd,ld,0])
    if fs.index(f)%int(os.environ.get('SH','20'))==0: print('r=%.4g '%ra,' '.join(o),flush=True)
for Y in YY: print('Y=%.0e total: exact %.5g , bounds %.5g , without the weights %.5g'%((Y,)+tuple(tot[Y][:3])))
