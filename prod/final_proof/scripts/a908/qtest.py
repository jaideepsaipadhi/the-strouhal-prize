import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2
from outres2 import dual,ED
G,c=load2(sys.argv[1]);r=G.residual(c,[np.zeros(G.nx)]*(G.K+1),[np.zeros(G.ns)]*(G.K+1));G.U=G.V=G.W=None;o,d=dual(G,r);print('NQ',NQ,'same space, by harmonic',' '.join('%d:%.1e'%(k,o[k]**.5) for k in sorted(o)));print('k0 by r',' '.join('%.0e'%max(v,0)**.5 for v in d[0]),' edges',ED)
