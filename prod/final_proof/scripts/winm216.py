"""winm216.py -- doc 216: m>=1 (Neumann-window) N0(W_i; m) = sup ||z_S,m||_{L2(1,b_i)}, m = 1..16, element windows. FLOAT (IND).
usage: python3 winm216.py hx k [core|ext]  -> JSON line {k, which, win_b, N0win_m: [[m1..m16] per window]}"""
import subprocess, json, sys, os, re
hx, k, which = sys.argv[1], sys.argv[2], sys.argv[3]
d = os.path.dirname(os.path.abspath(__file__))
E = [e['b'] for e in json.load(open(f'{d}/gs_sup_pol_k16.json'))['elements']][:-2]
env0 = dict(os.environ, OMP_NUM_THREADS='1')
if which == 'ext': env0.update(R='1000', RCP='20', RC='24'); E += [150, 300, 600]
ms = ','.join(str(m) for m in range(1, 17))
def run(**kw):
    out = subprocess.run(['python3', f'{d}/frozen216.py', hx, ms, k], env=dict(env0, **kw), capture_output=True, text=True).stdout
    return [float(v) for v in re.findall(r'm\w+:([0-9.eE+-]+)', out)]
print(json.dumps(dict(k=float(k), which=which, win_b=E, N0win_m=[run(DATA='win', RW=str(b)) for b in E])), flush=True)
