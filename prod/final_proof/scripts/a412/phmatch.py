# 757: is the prescribed strip base phase-locked to the disc orbit?  Compare harmonic-1 vorticity in the overlap.
import numpy as np, sys, os
ORB=os.environ.get('ORB','/tmp/R48M176/orbit.npz')
os.environ.update(RO='48',MM='64',NTG='256',KO='10',BCR='ext',H='0.1',M='3',K='3',RREF='1.5',PG='10',RWALL='1',GAL_R='48',GAL_BC_G='/tmp/g48_M176.npz',GAL_BC_M0='DTN',GAL_RE='50')
sys.argv=['i',ORB,os.environ.get('OSIZE','6,10,176,10,G8:2:24:3,Z8.0:96'),'none']
_g={'__file__':os.path.abspath('integ5.py'),'__name__':'x'}; exec(open('integ5.py').read().split("for k in range(-KO, KO + 1):")[0],_g)
rq=_g['rq']; mv=_g['mv'].astype(int); KG=_g['KG']; Om=_g['Om']; z=_g['z_'].copy(); z[KG]+=_g['bz'][KG]
print('z_ shape',z.shape,'KG',KG,'Om',Om,'rq',rq.min(),rq.max(),'mv',mv[:5],len(mv))
np.savez('/tmp/orbz.npz',z=z,rq=rq,mv=mv,KG=KG,Om=Om)
ps=_g['ps']; print('ps',type(ps),len(ps),[getattr(p,'shape',None) for p in ps[:3]]); ps=np.array(ps)
np.savez('/tmp/orbps.npz',ps=ps,rq=rq,mv=mv,KG=KG,Om=Om,z=z)
