# time of cform per point for several numbers of harmonics
import os,sys,time;sys.argv=['x','3'];src=open('cell2.py').read().split("if __name__=='__main__':")[0];exec(src)
for R,KM in ((1.05,31),(1.4,24),(2.5,18),(6.,15),(30.,14),(200.,13)):
    m=Modes(KM);n=49;r=np.full(n,R);th=np.linspace(.1,.4,n);B=base([R],th)[:,:,0];cform(m,r,th,B,maps=True);t=time.time();C,PM=cform(m,r,th,B,maps=True);print('r=%g KM=%d N=%d: %.2f ms per point'%(R,KM,m.N,(time.time()-t)/n*1e3),C.shape)
