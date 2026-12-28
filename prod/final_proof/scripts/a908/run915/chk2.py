import wakeorb as wo
zz=dict(z);TO_=wo._tangent_objects(zz)
from scipy.interpolate import BSpline
q=np.load(os.environ['TCACHE']+'_absorbed.npz',allow_pickle=True)['A'];rkA=ZC[0]['rk'];knA=np.log(rkA);t=np.r_[[knA[0]]*11,knA,[knA[-1]]*11];tx=np.r_[[0.]*11,np.linspace(0,1,53),[1.]*11]
pts=[(50.,.05),(50.,.4),(50.,2.),(700.,.01),(700.,.05),(700.,1.),(3000.,.01),(3000.,.5)]
for r,th in pts:
    rho=np.log(r);a,b,g=[float(v[0]) for v in absorb.abg(np.array([rho],LD))];from scipy.optimize import brentq;x=brentq(lambda v:a*v+b*np.sinh(g*v)-th,0,1,xtol=1e-15)
    o=[]
    for j in range(NW):
        S,T=np.sqrt(r)*np.cos(th/2),np.sqrt(r)*np.sin(th/2);tot=0.
        for lo,hi,rm,be in ((0,3,float(z['rm1']),float(z['be1'])),(4,99,float(z['rm']),float(z['be']))):
            p=wo._Part(TO_[j],lo,hi);ka=wo.switch(np.array([r]),rm,be)[0][0];tot+=ka*float(wo.fields(p,np.array([r]),np.array([th]))[0][0])
        # kernel form
        ps=0.;Z=(rho+1j*th)/2
        for pt,(lo,hi,rm,be) in enumerate(((0,3,float(z['rm1']),float(z['be1'])),(4,8,float(z['rm']),float(z['be'])))):
            ka=wo.switch(np.array([r]),rm,be)[0][0];P=0.;P0=0.
            for n in range(lo,hi+1):
                c=WT[j].PQ[0,n].astype(float);c=c[:,0]+1j*c[:,1];w=Z-1j*np.pi/2;w0=rho/2-1j*np.pi/2;P+=(np.exp(-n*Z)*sum(c[i]*w**i for i in range(6))).real;P0+=(np.exp(-n*rho/2)*sum(c[i]*w0**i for i in range(6))).real
            ps+=ka*(P-P0*(1-x))
        F=np.zeros((q.shape[1],63));F[:,1:-1]=q[j];Bx=BSpline.design_matrix([x],tx,11).toarray()[0];Br=BSpline.design_matrix([rho],t,11).toarray()[0];ps+=Br@F@Bx;o.append('%.6e/%.1e'%(tot,abs(ps-tot)))
    print('r=%g th=%g: '%(r,th)+' '.join(o))
print(z['nlow'],z['rm1'],z['be1'],z['rm'],z['be'])
