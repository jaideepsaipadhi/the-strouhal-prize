import sys; sys.argv=['x','0.95','1.0']
src=open('certify_osc.py').read().split('# ---- assembly')[0]
exec(src)
import faulthandler; faulthandler.enable()
g,L,b=gser('K6',acb(0.3)); print(g, L, b)
print('B0',B('K1',0,False,5.0)); print('B1',B('K6',1,False,5.0)); print('B2',B('K7',2,True,5.0))
