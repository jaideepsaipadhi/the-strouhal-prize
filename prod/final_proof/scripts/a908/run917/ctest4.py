# the critical field of the cell bounds (dbgmode2.py): smooth interpolant, exact energy of the reserve and of the weights per strip, against the bound of the strip
import sys,os;H_='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909';sys.path.insert(0,H_);st=int(os.environ['ST']);sys.argv=['cellm.py','cells','3','1','x','0/1'];src=open(H_+'/cellm.py').read().split("if os.environ.get('NSLOT0')")[0];__file__=H_+'/x.py';exec(compile(src,'cellm.py','exec'))
import mform;from scipy.interpolate import CubicSpline,make_interp_spline
L=[]
for s in range(1,6):
    o=np.load('%s_%d.npz'%(os.environ['MO'],s),allow_pickle=True)['out']
    for ra,rb,th,v,E,Es,(nY,nL,nR) in o: L.append((ra,th,v[nY:nY+nL][8*(len(th)-1):] if len(v[nY:nY+nL])==8*(len(th)-1)+len(th) else None,s,E))
L.sort(key=lambda q:q[0]);L=[q for q in L if q[2] is not None];print(len(L),'lines')
R_=np.array([q[0] for q in L]);rho=np.log(R_)
TG=np.unique(np.concatenate([np.linspace(0,np.pi,60),np.pi*np.geomspace(1e-4,1,80)]));TG=TG[np.r_[True,np.diff(TG)>1e-9]]
val=np.zeros((len(L),len(TG)))
for i,(ra,th,c,s,E) in enumerate(L):
    w=1/(.02+30/ra);f=lambda t:np.arcsinh(t*w)                                             # stretched angle ; psi is odd at theta = 0 and pi
    x=f(th);cs=make_interp_spline(x,c,5);val[i]=cs(f(TG));val[i,0]=val[i,-1]=0
sp=make_interp_spline(rho,val,5,axis=0)
ng=10;gx,gw=leggauss(ng);m_=Modes(0);rows=[]
D='%s/%d'%(os.environ['BB'],st);sel=[q for q in L if q[3]==st][::int(os.environ.get('EV','1'))]
for ra,th,c,s,E in sel:
    z=np.load('%s/c_%.6g.npz'%(D,ra));rb,th=float(z['rb']),z['th'];h1=np.log(rb/ra);rh=np.log(ra)+h1*(gx+1)/2;w1=gw*h1/2;V=[sp(rh,d) for d in range(3)];ex=res=0.;wst=[]
    w=1/(.02+30/ra);f=lambda t:np.arcsinh(t*w);SP=[make_interp_spline(f(TG),v.T,5) for v in V]
    def G(d1,d2,t):
        x=f(t);a=w/np.sqrt(1+(t*w)**2);b=-w**3*t/(1+(t*w)**2)**1.5
        if d2==0: return SP[d1](x).T
        if d2==1: return SP[d1](x,1).T*a
        return SP[d1](x,2).T*a*a+SP[d1](x,1).T*b
    for n in range(len(th)-1):
        ta,tb=th[n],th[n+1];h2=tb-ta;tq=ta+h2*(gx+1)/2;w2=gw*h2/2;rr=np.repeat(np.exp(rh),ng);tt=np.tile(tq,ng);U=np.stack([G(a,b,tq).ravel() for a,b in ((2,0),(1,1),(0,2),(1,0),(0,1),(0,0))],1);W=np.outer(w1,w2).ravel();bf=base(np.exp(rh),tq).reshape(7,KB+1,-1);i=TAB.get(key(ra,ta));e=[]
        for sw in (1,0):
            q=_t[i];mform.CELL.update(P=_P[i] if sw else np.zeros((4,1,1)),box=(np.log(q[0]),np.log(q[1]/q[0]),q[2],q[3]-q[2]),wt=np.zeros(6),pf=float(q[4]),g=(1.,1.),ch=1.);C=mform.cform(m_,rr,tt,bf)[:,:,0,:,0];e.append(np.einsum('p,pf,pfg,pg',W,U,C,U))
        ex+=e[0];res+=e[1]
    rows.append((ra,E,ex,res,res-ex));print('r=%.4g bound %.4e exact %.4e  reserve %.4e weights %.4e'%rows[-1],flush=True)
rows=np.array(rows);print('stage %d sums: bound %.5g exact %.5g reserve %.5g weights %.5g'%((st,)+tuple(rows[:,1:].sum(0))))
