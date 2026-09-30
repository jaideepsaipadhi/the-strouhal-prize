# C_u^W on the truncated domain: sup_{1<=|x|<=R} W(x) ∫_{1<=|y|<=R} |H(x-y)| W(y)^-2 dy, N57V §1 kernel bound at nu=2/65 (IND quadrature)
# also split: potential part 1/(2π|z|), ν∇Φ part, Φ part.  Local polar coords around x.
import numpy as np, sys
nu=2/65; a=1/(2*nu); c2=0.7278; c3=1/(2*np.sqrt(np.pi*nu))
R=float(sys.argv[1]) if len(sys.argv)>1 else 200.0
def Wf(y1,y2):
    r=np.hypot(y1,y2); return np.sqrt((1+r)*(1+r-y1))
t=np.concatenate([[0],np.geomspace(1e-5,np.pi,700)])
ph=np.unique(np.concatenate([np.pi-t,np.pi+t,np.linspace(0,2*np.pi,1500)]))
ph=ph[(ph>=0)&(ph<=2*np.pi)]
dph=np.gradient(ph)
def val(x1,x2):
    rho=np.concatenate([np.geomspace(1e-4,1,60),np.linspace(1,3*R,1500)[1:]])
    drho=np.gradient(rho)
    P,RH=np.meshgrid(ph,rho); DP,DR=np.meshgrid(dph,drho)
    y1=x1+RH*np.cos(P); y2=x2+RH*np.sin(P)
    ry=np.hypot(y1,y2); m=(ry>=1)&(ry<=R)
    z1=-RH*np.cos(P); d=RH-z1
    w=m/((1+ry)*(1+ry-y1))*RH*DP*DR
    p1=np.sum(w/(2*np.pi*RH)); p2=np.sum(w*c2*np.exp(-a*d/2)/RH); p3=np.sum(w*c3*np.exp(-a*d)/np.sqrt(RH))
    Wx=Wf(x1,x2); return Wx*p1,Wx*p2,Wx*p3
best=(0,None)
for r in [1.5,5,20,60,120,170,199]:
    for th in [0,0.02,0.1,0.3,0.7,1.5,2.5,np.pi]:
        v=val(r*np.cos(th),r*np.sin(th)); s=sum(v)
        print('r %6.1f th %.2f  pot %.3f  nuGradPhi %.3f  Phi %.3f  total %.3f'%(r,th,*v,s),flush=True)
        if s>best[0]: best=(s,(r,th))
print('SUP',best)
