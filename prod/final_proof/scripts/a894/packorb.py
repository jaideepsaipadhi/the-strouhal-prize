"""usage: packorb.py K out.npz : write OUT/orbit_K16 truncated to K harmonics in the packed format couple.py/w_s1.py read"""
import sys;from common import *
K=int(sys.argv[1]);z=np.load(sys.argv[3] if len(sys.argv)>3 else OUT+'/orbit_K16.npz');c=padK(z['c'],K);np.savez(sys.argv[2],x=gc.pack_x(c,float(z['Om']),SPEC%K));y,O=gc.unpack_x(np.load(sys.argv[2])['x'],SPEC%K);print('K',K,'roundtrip %.1e'%(np.linalg.norm(y-c)/np.linalg.norm(c)),'Om',O)
