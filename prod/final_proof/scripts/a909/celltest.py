"""909: direct test of Lemma 2 on single cells: for random smooth psi (sums of plane waves, all coupled time harmonics) the integral of u^T C u over the cell must be at least the cell bound evaluated at the moments of psi.
 usage: celltest.py "ra,rb,ta,tb;..." "f1,f2,.."     f: phase change of the waves across the cell (radians) ;  env as for cell2.py"""
import sys,os;HERE=os.path.dirname(os.path.abspath(__file__));a_=sys.argv[1:];sys.argv=['x','3','1'];src=open(HERE+'/cell2.py').read()
src=src.replace("            nI=m*m*H;F,neg=condense(F,nI);s.interior_neg+=neg;out.append(F)","            out.append(F)");exec(src.split("if __name__=='__main__':")[0])
rng=np.random.default_rng(0);sd=3;m=sd+1;NG=int(os.environ.get('NG','9'));CE=Cells(sd,NG);worst=1e9;nt=0
def test(ra,rb,ta,tb,freqs):
    global worst,nt
    F=CE.strip(ra,rb,np.array([ta,tb]))[0];H=CE.H;h1=np.log(rb/ra);h2=tb-ta;r0=np.log(ra);ng=12;gx,gw=leggauss(ng);X,Y=Leg(sd,h1),Leg(sd,h2);rh=r0+h1*(gx+1)/2;th=ta+h2*(gx+1)/2;w1,w2=gw*h1/2,gw*h2/2;PX,PY=X.at(gx),Y.at(gx);RR,TT=np.meshgrid(rh,th,indexing='ij');r=np.exp(RR.ravel());tt=TT.ravel();B=base(np.exp(rh),th).reshape(7,KB+1,-1);C,_=CE.low(CE.md[KMF(ra)],H,r,tt,B,(ra,ta));W=np.outer(w1,w2).ravel()
    for freq in freqs:
        res=[]
        for t in range(3):
            a=rng.normal(size=(3,H,4))*np.array([1,1,3,3]);a[:,:,0:2]*=freq/np.array([h1,h2]);amp=rng.normal(size=(3,H))
            def f(rho,th,d=(0,0)):
                o=0
                for q in range(3): p=a[q,:,0]*(rho[...,None]-r0)+a[q,:,1]*(th[...,None]-ta)+a[q,:,2];o=o+amp[q]*a[q,:,0]**d[0]*a[q,:,1]**d[1]*np.cos(p+np.pi/2*(d[0]+d[1]))
                return o
            I=np.einsum('iq,jp,q,p,qpa->ija',PX,PY,w1,w2,f(RR,TT)).reshape(-1,H);d=[I]
            for x in (r0,r0+h1): v=np.full(ng,x);d+=[np.einsum('jp,p,pa->ja',PY,w2,f(v,th)),np.einsum('jp,p,pa->ja',PY,w2,f(v,th,(1,0)))]
            for x in (ta,tb): v=np.full(ng,x);d+=[np.einsum('iq,q,qa->ia',PX,w1,f(rh,v)),np.einsum('iq,q,qa->ia',PX,w1,f(rh,v,(0,1)))]
            d+=[f(np.array([x]),np.array([y])) for x in (r0,r0+h1) for y in (ta,tb)];D=np.concatenate(d).ravel();lb=D@F@D;u=np.stack([f(RR,TT,k).reshape(-1,H) for k in ((2,0),(1,1),(0,2),(1,0),(0,1),(0,0))],1);ex=ps=0
            for p in range(len(W)): v=u[p].ravel();ex+=W[p]*(v@(C[p].reshape(6*H,6*H)@v));ps+=W[p]*(u[p,:3]**2).sum()*nu/r[p]**2
            res.append((ex,lb,(ex-lb)/ps));worst=min(worst,res[-1][2]);nt+=1
        print('r %.2f-%.2f th %.2f-%.2f, %d time functions, phase %.1f: '%(ra,rb,ta,tb,H,freq)+' ; '.join('exact %.6g bound %.6g slack %.1e'%v for v in res),flush=True)
for c in a_[0].split(';'): test(*[float(v) for v in c.split(',')],[float(v) for v in a_[1].split(',')])
print('%d tests: smallest slack (exact - bound)/(nu |grad z|^2 part) = %.2e'%(nt,worst))
