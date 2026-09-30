import numpy as np
exec(open('cuw.py').read().split('best=(0')[0].replace("R=float(sys.argv[1]) if len(sys.argv)>1 else 200.0","R=200.0"))
print('coarse',[round(v,3) for v in val(200.0,0.0)])
t=np.concatenate([[0],np.geomspace(1e-6,np.pi,1400)])
ph=np.unique(np.concatenate([np.pi-t,np.pi+t,np.linspace(0,2*np.pi,3000)])); ph=ph[(ph>=0)&(ph<=2*np.pi)]; dph=np.gradient(ph)
def val2(x1,x2):
    rho=np.concatenate([np.geomspace(1e-5,1,120),np.linspace(1,3*R,3000)[1:]]); drho=np.gradient(rho)
    P,RH=np.meshgrid(ph,rho); DP,DR=np.meshgrid(dph,drho)
    y1=x1+RH*np.cos(P); y2=x2+RH*np.sin(P); ry=np.hypot(y1,y2); m=(ry>=1)&(ry<=R)
    z1=-RH*np.cos(P); d=RH-z1; w=m/((1+ry)*(1+ry-y1))*RH*DP*DR
    Wx=Wf(x1,x2); return [Wx*np.sum(w/(2*np.pi*RH)),Wx*np.sum(w*c2*np.exp(-a*d/2)/RH),Wx*np.sum(w*c3*np.exp(-a*d)/np.sqrt(RH))]
v=val2(200.0,0.0); print('fine',[round(x,3) for x in v],'total',round(sum(v),3))
