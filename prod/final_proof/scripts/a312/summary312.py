"""312: table of street312 runs (float => IND).  usage: python3 summary312.py street312_*.json"""
import sys, json
h = f"{'run':44s} {'Kc':>3s} {'n':>4s} {'lam':>6s} {'Z0':>8s} {'Ghat':>8s} {'Z1proj':>8s} {'Z1inf':>8s} {'z12':>7s} {'r':>7s} {'r_noZ1':>7s} {'Z2':>7s} {'Y_K':>9s} {'Y_T':>9s} {'Bhat':>8s}  verdict"
print(h)
for f in sys.argv[1:]:
    d = json.load(open(f))
    print(f"{f.split('/')[-1][:44]:44s} {d['KC']:3d} {d['NC']:4d} {d['lam_reached']:6.3f} {d['Z0']:8.1e} {d['Ghat']:8.3g} {d['Z1proj']:8.3g} {d['Z1inf']:8.2g} "
          f"{d['z12']:7.3g} {d['r']:7.3g} {d['r_without_Z1']:7.3g} {d['Z2']:7.3g} {d['Y_K']:9.2e} {d['Y_T']:9.2e} {d['Bhat']:8.3g}  {d['verdict']}")
