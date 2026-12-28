import sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3 import *
rk=np.unique(snap(radial(*snap([E_('RA',1),E_('RB',1)]),1.)));thg=angular(rk,1.);print(os.environ.get('PSIH'),len(rk)-1,sum(len(t)-1 for t in thg),[(('%.3g'%rk[j]),len(thg[j])-1) for j in range(0,len(rk)-1,12)])
