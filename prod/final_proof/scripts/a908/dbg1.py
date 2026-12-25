import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2
G,c=load2(sys.argv[1]);u,v,o=G.ev(0,G.get(c,0));r=G.r[:,0]
for R in (60,200,650,1000,2000,2900,3100,3190,3210,3300,3500,5000,1e4,5e4):
    i=np.searchsorted(r,R)
    if i>=len(r): break
    th=G.th[i];o_=[]
    for a,b in ((0,3/np.sqrt(R)),(3/np.sqrt(R),6/np.sqrt(R)),(6/np.sqrt(R),.3),(.3,1),(1,2.5),(2.5,3.15)):
        m=(th>=a)&(th<b);o_.append('%.1e'%(abs(o[i][m]).max() if m.any() else 0))
    print('r=%6.0f  max|om0| for th*sqrt(r)<3, 3-6, then th<.3, .3-1, 1-2.5, >2.5: '%R,' '.join(o_))
