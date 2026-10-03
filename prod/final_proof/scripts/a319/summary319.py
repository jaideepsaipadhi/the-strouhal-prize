"""319: fold table.  usage: python3 summary319.py f319_*.json"""
import sys, json
print(f"{'run':24s} {'Kc':>3s} {'n':>4s} {'n_eta':>5s} {'inner':>5s} {'amps':>5s} {'cN':>5s} {'NO0':>3s} {'lam*':>7s} {'A1*':>7s} {'smin(J*)':>9s} {'|J^-1| path':>22s}  null-vector blocks (>0.2)")
for f in sys.argv[1:]:
    d = json.load(open(f)); c = d['continuation']; g = f"{c[0][2]:.3g}->{c[-1][2]:.3g}" if c else '-'
    nb = ' '.join(k for k, v in d['null_blocks'].items() if v > 0.2 and not k.startswith('-'))
    print(f"{f.split('/')[-1][5:-5]:24s} {d['KC']:3d} {d['NC']:4d} {d['NETA']:5d} {d['INNER']:5d} {d['AMPS'][:5]:>5s} {d['cN']:5.3g} {d['NO0']:3d} {d['lam_reached']:7.4f} {d['A1_reached']:7.4f} {d['smin']:9.2e} {g:>22s}  {nb}")
