# reaction of the outer solution on chi = B_0(rho)*1 (constant in theta), odd harmonics, straight from the solver's own rows; compared with ring.py's lifts
import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2
G,c=load2(sys.argv[1]);G.setbase(c);u,v,w=list(G.U),list(G.V),G.W;u[0]=u[0]-np.cos(G.th);v[0]=v[0]+np.sin(G.th);o=G.rows(u,v,w,G.conv(u,v,w,1))
for k in (1,3,5,7):
    r=G.get(o,k);one=np.ones(G.nx);s=r@one*2;print('k',k,'rows tested with 1: lines i=0..5 (both half planes)',' '.join('%.1e%+.1ei'%(x.real,x.imag) for x in s[:6]),' slope of B_0,B_1 in r: %.3f %.3f'%(G.Bend[1][0]/48,G.Bend[1][1]/48));print('     sum over lines 0..20: %.1e'%abs(s[:21].sum()))
