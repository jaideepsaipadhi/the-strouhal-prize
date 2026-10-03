import os, sys, io, contextlib, types
from flint import arb, ctx
ctx.prec = 120
M = types.ModuleType('r8c'); M.__file__ = '/root/cyl/prod/re65/agrp_r8c_Dint.py'
src = open(M.__file__).read().replace('R0 = arb(200)', 'R0 = arb(_os.environ.get("R0V","300"))')
sys.argv = [sys.argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, M.__file__, 'exec'), M.__dict__)
o = M.config('0.98', 7, verbose=False)
for k, v in o['Dparts'].items(): print(k, v.str(5))
for k in ('JR','J2R','CLW','Dcl','TbW','g','gform','lfac'): print(k, o[k].str(6))
print('CL_H', M.CL.str(6) if hasattr(M,'CL') else None, 'Tb', M.Tb.str(6), 'Zb', M.Zb.str(6))
