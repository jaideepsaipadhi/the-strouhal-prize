import os, sys, resource, time, numpy as np
sys.path.insert(0, '.')
def rss(): return open('/proc/self/status').read().split('VmRSS:')[1].split()[0]
def hw(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
def P(t): print('%-38s rss %6.2f GB  peak %6.2f GB' % (t, int(rss())/1e6, hw()/1e6), flush=True)
P('start')
import gal_core as gc, gal_fourier as gf, gal_jac as gj
size = os.environ['SZ']; d = np.load('/tmp/Lg6/orbit.npz', allow_pickle=True)
P('imports')
C = gc._core_for(size); P('core built (n=%d, nq=%d)' % (C.n, len(C.rq)))
import gal_newton as gn
x = gn.prolong_gal(d['x'], '6,10,128,10,G12:7,Z~40:48', size) if hasattr(gn, 'prolong_gal') else None
P('seed prolonged')
c, Om = gc.unpack_x(x, size); P('unpacked')
R = gc.residual(x, size); P('residual 1')
R = gc.residual(x, size); P('residual 2')
v = np.random.default_rng(0).standard_normal(len(x)) * 1e-3
Jv = gj.jac_action(x, v, size); P('jac_action 1')
Jv = gj.jac_action(x, v, size); P('jac_action 2')
import threading, gal_pc
peak = [0]; stop = [False]; trace = []
def mon():
    t0 = time.time()
    while not stop[0]:
        r = int(rss()); trace.append((time.time() - t0, r)); print('  t=%.0fs rss %.2f GB' % (time.time() - t0, r / 1e6), flush=True); time.sleep(20)
threading.Thread(target=mon, daemon=True).start()
try:
    pc = gal_pc.make_pc(x, size, memcap_gb=float(os.environ.get('CAP', 6)))
    P('pc built')
except Exception as e:
    print('PC fail', repr(e)[:200]); P('pc failed')
stop[0] = True
print('rss trace (s, GB):', ' '.join('%.0f:%.2f' % (t, r / 1e6) for t, r in trace[::5]))
