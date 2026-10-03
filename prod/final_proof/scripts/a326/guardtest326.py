import os,sys,json,numpy as np
sys.path.insert(0,'/root/cyl/prod/final_proof/scripts/gal')
m=json.loads(str(np.load(''+(sys.argv[1] if len(sys.argv)>1 else '/tmp/claude-0/sd/r300_exact326.npz')+'')['meta']))
import gal_bc as gb
try:
    gb.check_meta_convention(m,'test'); print('MATCH accepted', os.environ.get('GAL_DTN_KNZ'))
except RuntimeError as e: print('REFUSED:', str(e)[:160])
