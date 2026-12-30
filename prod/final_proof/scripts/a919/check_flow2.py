# the flow of 914 satisfies the vorticity equation: residual with own values and own differentiation
import sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a919')
import numpy as np
from flow2 import *
F=orbit();nu=.04;Om=0.3831607264698;Nt=64;tau=2*np.pi*np.arange(Nt)/Nt;E=np.array([np.ones(Nt)]+[f(k*tau)*2**.5 for k in range(1,18) for f in (np.cos,np.sin)])
Ed=np.array([0*tau]+[s*k*f(k*tau)*2**.5 for k in range(1,18) for s,f in ((-1,np.sin),(1,np.cos))])
for r0,r1,t0,t1 in [(1.,1.04,.5,.54),(1.2,1.24,2.,2.04),(2.,2.08,.9,.98),(3,3.12,.2,.24),(6,6.3,.1,.14),(10,10.4,.1,.13),(20,20.6,.05,.07),(47,48,.01,.03),(120,122,.0,.01),(300,303,.01,.016),(1000,1006,.004,.008),(9000,9500,0.001,.004),(1e5,1.1e5,.0002,.001)]:
    n=12;g=gauss(n)[0];hr,ht=np.log(r1/r0)/2,(t1-t0)/2;rm,tm=(np.log(r0)+np.log(r1))/2,(t0+t1)/2;R=np.exp(rm+g*hr);T=tm+g*ht;V=F.values(R,T);xq=np.array([-.4,.1,.5]);D=interp_matrices(g,xq,range(5))
    d=lambda i,j:np.einsum('ab,cbd,ed->cae',D[i],V,D[j])/hr**i/ht**j
    rho=rm+xq*hr;th=tm+xq*ht;r=np.exp(rho);e2=r[None,:,None]**-2.
    psr,pst=d(1,0),d(0,1);psr[0]+=r[:,None]*np.sin(th);pst[0]+=r[:,None]*np.cos(th)
    L=d(2,0)+d(0,2);Lr=d(3,0)+d(1,2);Lt=d(2,1)+d(0,3);LL=d(4,0)+2*d(2,2)+d(0,4);z=e2*L;zr=e2*(Lr-2*L);zt=e2*Lt;Lz=e2*(LL-4*Lr+4*L)
    f=lambda a,W:np.einsum('ct,cae->tae',W,a)
    res=Om*f(z,Ed)+e2*(f(pst,E)*f(zr,E)-f(psr,E)*f(zt,E))-nu*e2*f(Lz,E)
    print('r %8g th %6.3f : |residual| %.1e   sizes: time %.1e  transport %.1e  viscous %.1e'%(r0,t0,abs(res).max(),abs(Om*f(z,Ed)).max(),abs(e2*(f(pst,E)*f(zr,E)-f(psr,E)*f(zt,E))).max(),abs(nu*e2*f(Lz,E)).max()))
