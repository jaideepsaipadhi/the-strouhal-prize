"""909: direct test of Lemma 2 on single cells: for random smooth psi the integral of u^T C u over the cell must be at least the cell bound evaluated at the moments of psi; for psi of low degree in small cells the two nearly agree."""
import sys,os;HERE=os.path.dirname(os.path.abspath(__file__));os.environ.setdefault('TAU','1,1,1,1,.7,.35,0');sys.argv=['x','3','1'];src=open(HERE+'/cell2.py').read();src=src.replace("            nI=m*m*H;F,neg=condense(F,nI);s.interior_neg+=neg;out.append(F)","            out.append(F)");exec(src.split("if __name__=='__main__':")[0])
K1F=lambda r:5
KMF=lambda r:10
rng=np.random.default_rng(0);sd=3;m=sd+1;CE=Cells(sd);H=11
def test(ra,rb,ta,tb,freq,deg=None):
    F=CE.strip(ra,rb,np.array([ta,tb]))[0];h1=np.log(rb/ra);h2=tb-ta;r0=np.log(ra);ng=16;gx,gw=leggauss(ng);X,Y=Leg(sd,h1),Leg(sd,h2);res=[]
    for t in range(4):
        a=rng.normal(size=(3,H,4))*np.array([1,1,3,3]);a[:,:,0:2]*=freq/np.array([h1,h2]);amp=rng.normal(size=(3,H))
        def f(rho,th,d=(0,0)):                                               # sum of plane waves: derivative d in (rho, theta); shape (..., H)
            o=0
            for q in range(3):
                p=a[q,:,0]*(rho[...,None]-r0)+a[q,:,1]*(th[...,None]-ta)+a[q,:,2];o=o+amp[q]*a[q,:,0]**d[0]*a[q,:,1]**d[1]*np.cos(p+np.pi/2*(d[0]+d[1]))
            return o
        rh=r0+h1*(gx+1)/2;th=ta+h2*(gx+1)/2;w1,w2=gw*h1/2,gw*h2/2;PX,PY=X.at(gx),Y.at(gx);RR,TT=np.meshgrid(rh,th,indexing='ij')
        I=np.einsum('iq,jp,q,p,qpa->ija',PX,PY,w1,w2,f(RR,TT)).reshape(-1,H);d=[I]
        for x in (r0,r0+h1): v=np.full(ng,x);d+=[np.einsum('jp,p,pa->ja',PY,w2,f(v,th)),np.einsum('jp,p,pa->ja',PY,w2,f(v,th,(1,0)))]
        for x in (ta,tb): v=np.full(ng,x);d+=[np.einsum('iq,q,qa->ia',PX,w1,f(rh,v)),np.einsum('iq,q,qa->ia',PX,w1,f(rh,v,(0,1)))]
        d+=[f(np.array([x]),np.array([y])) for x in (r0,r0+h1) for y in (ta,tb)];D=np.concatenate(d).ravel();lb=D@F@D
        r=np.exp(RR.ravel());tt=TT.ravel();B=base(np.exp(rh),th).reshape(7,KB+1,-1);C,_=CE.low(Modes(10),H,r,tt,B,(ra,ta));u=np.stack([f(RR,TT,k).reshape(-1,H) for k in ((2,0),(1,1),(0,2),(1,0),(0,1),(0,0))],1);W=np.outer(w1,w2).ravel();ex=np.einsum('n,nfa,nfagb,ngb->',W,u,C.reshape(-1,6,H,6,H),u,optimize=True);ps=np.einsum('n,nfa,nfa->',W,u[:,:3],u[:,:3]);res.append((ex,lb,lb<=ex+1e-9*abs(ex)))
    print('cell %.2f<r<%.2f, %.2f<th<%.2f, waves with %.1f radians per side: '%(ra,rb,ta,tb,freq)+' ; '.join('exact %.4g bound %.4g %s'%v for v in res))
for c in ((1.,1.2,2.2,2.55),(1.66,2.,.7,1.05),(5.,6.1,.09,.175),(20.,22.2,.0,.0875),(20.,22.2,1.4,1.8),(90.,93.,.02,.05)):
    for fr in (.3,1.,3.,8.): test(*c,fr)
