import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2
G,c=load2(sys.argv[1])
for k in range(G.K+1):
    u,v,w=G.ev(k,G.get(c,k));r=G.r[:len(w),0];o=[]
    for R in (48.5,60,80,110,150,200,260,400,650,1000,1500,2000,2500,3000,3190,4000,1e4,5e4,9.5e4):
        i=np.searchsorted(r,R)
        if i<len(r): o.append('%g:%.0e'%(R,np.hypot(abs(u[i]),abs(v[i])).max()))
    print('k',k,'max|u| ',' '.join(o))
u,v,w=G.ev(0,G.get(c,0));print('far k=0: r*u_r at theta~pi/2:',[(round(float(G.r[i,0])),(G.r[i,0]*np.interp(np.pi/2,G.th[i],u[i].real)).round(4)) for i in range(0,len(G.r),len(G.r)//14)],' drag/2pi=',1.40515/2/np.pi)
print('grid tail',G.rk[-40::4].round(0))
