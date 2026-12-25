import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2
G,c=load2(sys.argv[1]);u,v,o=G.ev(0,G.get(c,0));r=G.r[:,0];j=np.argmin(abs(G.th[np.searchsorted(r,3100)]-.6))
i=np.searchsorted(r,3170);print('theta',G.th[i,j]);print('om at successive quadrature points (6 per cell):');print(' '.join('%.1e'%x for x in o[i:i+36,j].real));print('r',' '.join('%.0f'%x for x in r[i:i+36:6]))
i=np.searchsorted(r,2900);print(' '.join('%.1e'%x for x in o[i:i+24,j].real))
# angular shape
i=np.searchsorted(r,3100);print('angular shape at r=3100:',' '.join('%.2f:%.0e'%(G.th[i,q],o[i,q].real) for q in range(140,288,6)))
