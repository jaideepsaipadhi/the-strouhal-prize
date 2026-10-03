"""ZONE_SPEC sec.11 #8 production PROXY (final test, 2026-10-02).
At production a converged single-zone M_out orbit does not fit (M=400 single: ~96 GB PC), so the zone8 judge cannot get
its S_Mout/S_Min inputs.  Proxy: S_Min := the zone orbit TRUNCATED to single-zone |m|<=M_in (no Newton), S_Mout := the zone
orbit itself (on outer elements the zone space IS the M_out space, so its own edge/B_sm decides 'M_out resolves').
Validated locally at R=100 (8,6,24,2, Z~10.04:12): proxy gain on resolved elements agrees with the converged-orbit judge
(see ZONE_RUNBOOK.md).  Truncation is a lower bound on what a converged M_in orbit shows only in the (B) sense; (A)-inner
is trivially ~1 for the proxy and is therefore informational.
usage: GAL_ZONE unset; python3 zone8_proxy.py ZONE_ORBIT.npz OUT_TRUNC.npz      (then def350 on OUT_TRUNC, zone8_def350.py)"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(HERE, '..', 'gal'), os.path.join(HERE, '..')]
os.environ.pop('GAL_ZONE', None)
import gal_core as gc, gal_newton as gn
src, dst_path = sys.argv[1], sys.argv[2]
z = np.load(src, allow_pickle=True); meta = json.loads(str(z['meta']))
ssize = meta.get('size_spec') or meta['size']['spec']; ssize = gc.size_str(ssize)
toks = ssize.split(',')
zt = [t for t in toks if t.startswith('Z') and t != 'Z0']
if not zt: sys.exit('zone8_proxy: %s is single-zone' % src)
M_in = int(zt[0][1:].split(':')[1])
dtoks = [t for t in toks if not t.startswith('Z')]; dtoks[2] = str(M_in)
dsize = gc.size_str(','.join(dtoks))
x = gn.prolong_gal(z['x'], ssize, dsize)
meta = dict(meta); meta['size'] = gc.size_meta(dsize); meta['size_spec'] = dsize; meta['zone8_proxy'] = 'truncation of ' + src
np.savez(dst_path, x=x, meta=json.dumps(meta))
print('zone8_proxy: %s (%s) -> %s (%s)' % (src, ssize, dst_path, dsize))
