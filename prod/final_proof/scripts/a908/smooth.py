"""914: removes node-to-node oscillations of the computed spline part of harmonic 0 far out.  For r > ra the radial dependence (at fixed angular index) is replaced by its least squares fit on a coarser nested mesh ;
   for large r by a combination of r^-4.5, r^-5, r^-5.5 (the next terms of the wake), fitted on f1 < r < f2 and used to the end of the mesh.   smooth.py FILE OUT 'r:step,...' (or - : no fit on a coarser mesh) ra rb f1 f2 b1 b2 c1 c2     (switched off smoothly between c1 and c2)"""
import sys,numpy as np;_a=sys.argv[1:];sys.argv=['x'];from absorb import *
q=dict(np.load(_a[0]));FIT=_a[2]!='-';st=[(float(p.split(':')[0]),float(p.split(':')[1])) for p in (_a[2] if FIT else '1:.1,2:.1').split(',')];ra,rb,f1,f2,b1,b2,c1,c2=[float(v) for v in _a[3:11]];kn=np.log(q['rk']);t=np.r_[[kn[0]]*PD,kn,[kn[-1]]*PD].astype(LD);NR=len(t)-PD-1;g=np.array([t[i+1:i+PD+1].sum()/PD for i in range(NR)]);g[0]=t[0];g[-1]=t[-1];C=q['c'][0][:,:,0].astype(LD);R=full(t,PD,g)
end=int(np.where(abs(C).max(1)>0)[0].max())                                                     # last computed coefficient
i0=int(np.searchsorted(kn,np.log(ra)));kc=[kn[i0]];top=kn[min(end+1,len(kn)-1)]
while True:
    h=np.interp(kc[-1],np.log([a for a,_ in st]),[b for _,b in st]);j=int(np.argmin(abs(kn-kc[-1]-h)));j=max(j,int(np.searchsorted(kn,kc[-1],side='right')))
    if kn[j]>=top-.4*h: break
    kc.append(kn[j])
kc=np.r_[kc,top];tc=np.r_[[kc[0]]*PD,kc,[kc[-1]]*PD].astype(LD);V=R@C;s=(g>=kc[0])&(g<=kc[-1]);x=g[s];w=np.sqrt(np.gradient(x.astype(float)))
def lsq(A,V,w):
    Q,T=np.linalg.qr((A*w[:,None]).astype(float));c=np.linalg.solve(T,Q.T@(V*w[:,None]).astype(float)).astype(LD)
    for _ in range(2): c=c+np.linalg.solve(T,Q.T@((V-A@c)*w[:,None]).astype(float))
    return c
A=full(tc,PD,x);F=A@lsq(A,V[s],w);print('coarse radial mesh: %d intervals ; largest change %.1e of %.1e'%(len(kc)-1,abs(F-V[s]).max(),abs(V[s]).max()));W=V.copy()
if FIT: W[s]=F
step=lambda u:(lambda u:u**4*(35-84*u+70*u**2-20*u**3))(np.clip(u,0,1));f=(g>np.log(f1))&(g<np.log(f2));bas=lambda y:np.stack([np.exp(-p*(y-LD(np.log(f1)))) for p in (4.5,5.,5.5)],1);cf=lsq(bas(g[f]),W[f],np.sqrt(np.gradient(g[f].astype(float))));T_=bas(g)@cf;print('tail: misfit on the fit region %.1e of %.1e ; size at the end of the mesh %.1e'%(abs(T_-W)[f].max(),abs(W[f]).max(),abs(T_[-1]).max()))
b=step((g-np.log(b1))/np.log(b2/b1))[:,None];W=(1-b)*W+b*T_;u=np.clip((g-np.log(c1))/np.log(c2/c1),0,1);W=W*(1-u**8*(6435-40040*u+108108*u**2-163800*u**3+150150*u**4-83160*u**5+25740*u**6-3432*u**7))[:,None];N=solve(R,W);y=((g-np.log(ra)-.3*np.log(rb/ra))/(.7*np.log(rb/ra)));ch=(1-step(y))[:,None];o=ch*C+(1-ch)*N;print('last four coefficients set to zero, they were %.1e'%abs(o[-4:]).max());o[-4:]=0
q['c']=q['c'].copy();q['c'][0][:,:,0]=o.astype(float);np.savez(_a[1],**q);r=np.exp(g.astype(float))
for lo,hi in ((300,450),(450,600),(600,800),(1000,1300),(1700,2300),(2600,3000),(3500,4000),(4000,4600),(5000,5600)): i=(r>=lo)&(r<hi);print('%g-%g: change %.1e of %.1e'%(lo,hi,abs(o-C)[i].max(),abs(o)[i].max()),end=' ; ')
print()
