"""903: packed orbits s5 + 1e-3*(unit-X mode U or V)"""
import sys;sys.path.insert(0,'../a894')
from common import *
K=10;z=np.load(OUT+'/orbit_s5.npz');c=padK(z['c'],K)
for T,n in (('U',5168.),('V',971.)):
    m=np.load('/tmp/mode%s_g5.npz'%T);np.savez('/tmp/dir_m%s_orb.npz'%T,x=gc.pack_x(c+1e-3/n*m['c'],float(z['Om'])+1e-3/n*float(m['om']),SPEC%K))
