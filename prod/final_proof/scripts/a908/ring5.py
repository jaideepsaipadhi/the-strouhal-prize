# reaction of the outer solution as an angular function: compare the solver's rows (i=0,1) with -2 pi R T(th) computed pointwise
import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2
G,c=load2(sys.argv[1]);G.setbase(c);u,v,w=list(G.U),list(G.V),G.W;u[0]=u[0]-np.cos(G.th);v[0]=v[0]+np.sin(G.th);ro=G.rows(u,v,w,G.conv(u,v,w,1));lr=np.array([np.log(48.)]);r,th,tx,*_=[a[0] for a in G.geo(lr,G.xi)];tr0=G.geo(lr,G.xi)[4][0]
for k in (3,5):
    R=G.get(ro,k)
    # pointwise T on r=48 from the splines: extrapolate T from the first quadrature lines
    n=8;x=G.r[:n,0]-48;T=1j*k*G.Om*v[k][:n]-0*u[k][:n];N=G.conv(u,v,w,1)[1][k][:n];F=G.full(k,G.get(c,k))
    om=w[k][:n];ch=np.polynomial.polynomial;co=ch.polyfit(x,np.concatenate([(1j*k*G.Om*v[k][:n]+N),om],1),7);T0=co[0,:G.ns]-nu*co[1,G.ns:]
    f=-2*48*(T0*tx*G.wx)                                   # reaction density for test functions (value) : - R int T a dth, both halves
    for a,name in ((np.ones(G.ns),'1'),(np.cos(th),'cos th'),(np.cos(3*th),'cos 3th'),((th<.5)*1.,'th<.5')):
        if name!='th<.5':
            A=G.proj_xi(k,a);Ad=G.proj_xi(k,tr0/48*{'1':0*th,'cos th':-np.sin(th),'cos 3th':-3*np.sin(3*th)}[name]);P1=G.Bend[1][1]/48;s=2*(A@(R[0]+R[1]))+2*(Ad@R[1])/P1
        else: s=np.nan
        print('k',k,name,' rows: %s   pointwise: %s'%(s,(f*a).sum()))
