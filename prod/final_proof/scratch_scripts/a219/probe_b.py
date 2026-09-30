import sys; sys.path.insert(0,'.')
import r8c_trace as M
from flint import arb
e0=M.e0
for l,R in [(a,b) for a in ('0.10','0.15','0.20','0.25','0.30','0.37') for b in (6,6.5,7,8)]:
    try: o=M.config(l,R)
    except AssertionError as ex: print(l,R,'assert',ex); continue
    t=M.TRACE
    print(l,R,'g %.5f'%M.lo(o['g']),'CTW %.5f'%M.up(o['CTW']),'d1 %.4f'%M.up(o['d1']),'dc %.4f'%M.lo(t['dc']),'vR2 %.3f->%.3f'%(M.up(t['vR2old']),M.up(t['vR2'])),'e0C %.4f'%M.up(e0*o['CTW']),'Tb %.6f'%M.up(o['TbW']),flush=True)
