import sys
sys.argv = ['ag307.py', '21']
src = open('ag307.py').read(); src = src[:src.index("print('307 ag:")]
ns = {}; exec(compile(src, 'ag307.py', 'exec'), ns)
for nm in ('FV0', 'FVe', 'K'):
    print(nm, {k: '%.3f' % ns['up'](ns['supR'](ns['mult_fun'](ns['OPS'][nm], k), 0, 30, 1500)) for k in ns['COMP'] if ns['mult_fun'](ns['OPS'][nm], k) is not None})
