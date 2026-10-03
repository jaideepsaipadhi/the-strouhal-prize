# breakdown of transfer core/tail and H-smoothing per component (diagnostic only)
import runpy, sys
sys.argv = ['ag307.py', '21']
src = open('ag307.py').read()
src = src[:src.index("print('307 ag:")]
ns = {}; exec(compile(src, 'ag307.py', 'exec'), ns)
up = ns['up']; R = ns['R']; arb = ns['arb']
for nm in ('O1_e', 'F'):
    parts = ns['OPS'][nm]
    for k in ns['COMP']:
        f = ns['mult_fun'](parts, k)
        if f is None: continue
        hc = R/200; acc = {}
        for i in range(200):
            x0 = hc*i; x1 = hc*(i+1); X = arb(((x0+x1)/2).mid(), (hc/2).mid()*1.000001)
            ty = ns['core_types'](X, arb(0))
            for t, comps in ty.items():
                if k in comps:
                    v = comps[k]; acc[t] = acc.get(t, 0) + (f(X)*v)**2*(X*X/4).exp()*hc
        print(nm, k, 'sup %.4f' % up(ns['supR'](f)), 'Qratio %.4f' % (up(ns['QR'][k]) if k in ns['QR'] else 0), ' core', {t: '%.3g' % up(v.sqrt()) for t, v in acc.items()}, 'tailsup %.3g' % up(ns['supR'](f, R, 60, 500)))
