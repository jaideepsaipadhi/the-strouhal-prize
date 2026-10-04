# 142 §4: certified table Lambda_R(k), Lambda_c(k), k = 0..KMAX, from the node runs (ka_out/ka_k{k}.npz/.json)
# and the half-plane Plancherel bounds Q_k (ka_planch.json).
#   Lambda_R(k) <= max( max_{x-cells, D <= D_T} W sqrt(min(Q_k^2, N_C^{(k_i)})),  tail_LR(k_i) ),  k_i = largest node <= k
#   Lambda_c(k) <= max( max W sqrt(N_rho^{(k_i)}), tail_rho(k_i) ), rho = 98, 99
# Valid because the majorant B_k (hence every N^{(k)} cell sum and the tails) is non-increasing in k (142 §3.6).
# k = 0: grid part only (D <= D_T); the k = 0 far tail is NOT covered (142 §6).
# Usage: python3 ka_table.py [KMAX]  -> ka_table.json, ka_table.log (stdout)
import json, os, sys, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'ka_out')
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1100
nodes = sorted(int(os.path.basename(f)[4:-4]) for f in glob.glob(os.path.join(OUT, 'ka_k*.npz')))
PL = json.load(open(os.path.join(HERE, 'ka_planch.json')))['table']
old = json.load(open(os.path.join(HERE, 'kn0_kernel.json')))
ind79 = {1: 239.6, 2: 219.0, 4: 167.1, 8: 110.8, 16: 72.6, 32: 48.7, 64: 34.5, 128: 25.1, 256: 18.2, 400: 14.8}
c79 = {0: 188.6, 1: 159.1, 2: 134.1, 4: 97.3, 8: 50.3, 16: 12.4, 32: 2.96, 64: 1.49, 128: 0.75, 256: 0.37, 400: 0.24}
cache = {}
def node(k):
    if k not in cache:
        z = np.load(os.path.join(OUT, f'ka_k{k}.npz')); js = json.load(open(os.path.join(OUT, f'ka_k{k}.json')))
        cache[k] = (z['W'], z['NC'], z['N98'], z['N99'], js)
    return cache[k]
rows = {}
for k in range(0, KMAX + 1):
    cand = [n for n in nodes if n <= k and (n > 0 or k == 0)]
    if not cand: continue
    ki = max(cand)
    W, NC, N98, N99, js = node(ki)
    if k > 0:
        if str(k) in PL: Q = PL[str(k)]['Q']
        elif str(k) in old['P']: Q = old['P'][str(k)]          # Q_k <= P_k (99, arb) when Q_k was not computed
        else: continue
        LRg = float((W*np.sqrt(np.minimum(NC, Q*Q))).max())
        tail = js['tail_LR']; t98, t99 = js['tail_Lc98'], js['tail_Lc99']
    else:
        LRg = float((W*np.sqrt(NC)).max()); tail = t98 = t99 = float('nan')
    L98 = float((W*np.sqrt(N98)).max()); L99 = float((W*np.sqrt(N99)).max())
    rows[k] = dict(node=ki, LR=max(LRg, tail) if k > 0 else LRg, LR_grid=LRg, LR_tail=tail,
                   Lc98=max(L98, t98) if k > 0 else L98, Lc99=max(L99, t99) if k > 0 else L99, DT=js['DT'])
json.dump(dict(nodes=nodes, table={str(k): v for k, v in rows.items()}), open(os.path.join(HERE, 'ka_table.json'), 'w'), indent=0)
print(f"nodes: {nodes}")
print("   k | node | Lambda_R (grid / tail)        | 99 bound | 79 IND | Lambda_c 98 / 99      | 99 c98/c99      | 79 c IND")
ot = old['table']
for k in [0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 100, 128, 200, 256, 289, 290, 400, 700, 1000, 1100]:
    if k not in rows: continue
    r = rows[k]; o = ot.get(str(k), {})
    print(f"{k:5d} | {r['node']:4d} | {r['LR']:8.2f} ({r['LR_grid']:8.2f} / {r['LR_tail']:7.2f}) | {o.get('LR', float('nan')):8.2f} | {ind79.get(k, float('nan')):6.1f} | "
          f"{r['Lc98']:8.2f} / {r['Lc99']:8.2f} | {o.get('Lc98', float('nan')):7.1f}/{o.get('Lc99', float('nan')):7.1f} | {c79.get(k, float('nan')):6.2f}")
ks = [k for k in rows if k >= 290]
if ks:
    print(f"sup_(290<=k<={max(ks)}) Lambda_R <= {max(rows[k]['LR'] for k in ks):.3f}   (99: 26.57)")
    print(f"sup_(290<=k<={max(ks)}) Lambda_c <= {max(max(rows[k]['Lc98'], rows[k]['Lc99']) for k in ks):.3f}")

# ---- C_TA under SPLIT (99 §3.1 formula, same plug-ins), with the new kernel constants; k = 0 keeps 66/79 float values
Lam, nu, vbar, G_A, Lh = 6.025, 2/65, 0.25, 0.15, 33.343
def cta(LR, LC):
    return Lh/Lam**2 + LR*(1/Lam**2 + 2*nu/Lam + nu/(98*Lam**2) + 2*vbar/Lam + G_A/Lam**2) + nu*LC*(math.sqrt(2) + 1)/Lam
tot = cta(292.5, 188.6)**2; tot99 = tot; have = True
for k in range(1, 290):
    if k not in rows: have = False; break
    r = rows[k]; tot += 2*((1 + k)*cta(r['LR'], max(r['Lc98'], r['Lc99'])))**2
if have:
    print(f"C_TA (SPLIT, |k|<290, Lam=6.025) with 142 constants: {math.sqrt(tot):.4g}   (99: 2.354e4)")
