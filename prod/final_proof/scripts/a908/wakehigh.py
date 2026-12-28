"""914: more terms of the explicit wake.  The computed spline part of harmonic 0 for r in (f1,f2) is fitted by the next orders of the expansion (constants c_n, d_n for n = 10, 12, ...) ; these terms are moved from the spline to the explicit part.
   wakehigh.py FILE WAKE NNEW f1 f2 OUTFILE OUTWAKE [c1 c2]      (c1, c2: the rest of the spline part is switched off between c1 and c2)"""
import sys,numpy as np;_a=sys.argv[1:];sys.argv=['x'];from absorb import *
from wakeorb import _Part,fields,switch
q=dict(np.load(_a[0]));z=dict(np.load(_a[1]));N1=int(_a[2]);f1,f2=float(_a[3]),float(_a[4]);N0=int(z['N']);nq=len(z['q']);n1=(N1-N0)//2*2;kn=np.log(q['rk']);nx=int(q['nxi']);t=np.r_[[kn[0]]*PD,kn,[kn[-1]]*PD].astype(LD);tx=np.r_[[0]*PD,np.arange(nx+1),[nx]*PD].astype(LD)/nx;NR=len(t)-PD-1
g=np.array([t[i+1:i+PD+1].sum()/PD for i in range(NR)]);g[0]=t[0];g[-1]=t[-1];gx=np.array([tx[i+1:i+PD+1].sum()/PD for i in range(nx+PD)]);px=gx[1:-1];X=full(tx,PD,px)[:,1:-1];R=full(t,PD,g);C=q['c'][0][:,:,0].astype(LD);V=(R@C@X.T).astype(float);a,b,gm=abg(g);th=(a[:,None]*px+b[:,None]*np.sinh(gm[:,None]*px)).astype(float);r=np.exp(g.astype(float))[:,None]*np.ones(len(px));rm,be=float(z['rm']),float(z['be']);i=r[:,0]>rm*np.exp(-6.2/be)
def high(qq):
    """ka2 * (terms n > N0 of the wake with the constants qq) at the interpolation points"""
    o=np.zeros(V.shape);W=wake(dict(z,N=np.array(N1),q=qq));o[i]=switch(r[i],rm,be)[0]*fields(_Part(W,N0+1,99),r[i],th[i])[0];return o
q0=np.r_[z['q'],np.zeros(n1)];B0=high(q0);s=(r[:,0]>f1)&(r[:,0]<f2);w=(np.sqrt(np.gradient(g.astype(float)))/abs(V).max(1).clip(1e-300))[s][:,None];sc=[1e3*30.**(nq-1+j)//1 for j in range(n1)];sc=[max(abs(z['q'][-2]),1.)*30.,max(abs(z['q'][-1]),1.)*30.]*(n1//2);H=[]
for j in range(n1): H.append((high(q0+np.eye(len(q0))[nq+j]*sc[j])-B0))
A=np.stack([(h[s]*w).ravel() for h in H],1);y=((V-B0)[s]*w).ravel();nr=np.linalg.norm(A,axis=0);c,_,rk_,sv=np.linalg.lstsq(A/nr,y,rcond=1e-10);c=c/nr;q1=q0.copy();q1[nq:]=c*np.array(sc);T=high(q1);res=V-T;print('new constants',q1[nq:],'singular values',sv)
for lo,hi in ((600,900),(900,1200),(1200,1600),(1600,2200),(2200,3000),(3000,4000),(4000,6000)): m=(r[:,0]>=lo)&(r[:,0]<hi);print('%g-%g: spline part %.1e -> %.1e'%(lo,hi,abs(V[m]).max(),abs(res[m]).max()),end=' ; ')
print();res=res.astype(LD)
if len(_a)>7: u=np.clip((g-np.log(float(_a[7])))/np.log(float(_a[8])/float(_a[7])),0,1);res=res*(1-u**8*(6435-40040*u+108108*u**2-163800*u**3+150150*u**4-83160*u**5+25740*u**6-3432*u**7))[:,None]
D=solve(X,solve(R,res-V.astype(LD)).T).T;o=C+D                                                      # C stays exactly as it is where nothing changes
o[:2]=0;o[-4:]=0;q['c']=q['c'].copy();q['c'][0][:,:,0]=o.astype(float);np.savez(_a[5],**q);np.savez(_a[6],**dict(z,N=np.array(N1),q=q1))
