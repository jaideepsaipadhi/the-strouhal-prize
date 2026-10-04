"""win216.py -- doc 216: m=0 (0F, flux-tail) windowed N0(W_i) = sup ||z_S||_{L2(1,b_i)} for element windows (gs_sup edges),
core (R=100,S1) and ext (R=1000,S2); plus global 0F N0 (with flux), N1 (allHm1) and m>=1 maxima. FLOAT (IND).
usage: python3 win216.py hx k [core|ext]   -> JSON line"""
import subprocess, json, sys, os, re
hx, k, which = sys.argv[1], sys.argv[2], sys.argv[3]
d = os.path.dirname(os.path.abspath(__file__))
E = [e['b'] for e in json.load(open(f'{d}/gs_sup_pol_k16.json'))['elements']][:-2]   # b_i up to 94.79
env0 = dict(os.environ, OMP_NUM_THREADS='1')
if which == 'ext': env0.update(R='1000', RCP='20', RC='24'); E += [150, 300, 600]
Rtop = '99.8' if which == 'core' else '998'
def run(ms, **kw):
    out = subprocess.run(['python3', f'{d}/frozen216.py', hx, ms, k], env=dict(env0, **kw), capture_output=True, text=True).stdout
    return [float(v) for v in re.findall(r'm\w+:([0-9.eE+-]+)', out)]
res = dict(k=float(k), which=which, hx=float(hx))
res['win_b'] = E; res['N0win0'] = [run('0F', DATA='win', RW=str(b), TAIL='1')[0] for b in E]
res['N0_0F'] = run('0F', DATA='win', RW=Rtop, TAIL='1')[0]
ms = ','.join(str(m) for m in range(1, 17))
res['N0_m'] = run(ms, DATA='allL2'); res['N1_0F'] = run('0F', DATA='allHm1')[0]; res['N1_m'] = run(ms, DATA='allHm1')
if which == 'core': res['yS_0F'], res['yS_0Z'] = run('0F,0Z', DATA='core'); res['yS_m'] = run(ms, DATA='core')
print(json.dumps(res), flush=True)
