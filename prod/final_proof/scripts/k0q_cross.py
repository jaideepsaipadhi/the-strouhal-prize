"""k0q_cross.py -- 170: ||K_E|| for the cross term u -> S_A div(1_{r>R1}(E(x)u + u(x)E)), E = exact unit drag / lift
Oseenlet (k0q_fields), on k0b_ops' window (same discretisation as 130 K_rr).  FLOAT, IND.
python k0q_cross.py R1 Xin hx hy"""
import sys, json, numpy as np
import k0b_ops as O, k0q_fields as F
R1, Xin, hx, hy = map(float, sys.argv[1:5])
b = O.Box(R1, Xin, max(1.2*R1, 5*np.sqrt(4*O.nu*Xin)), hx, hy, P=3)
ad, wd, al, wl = F.parts(b.X, b.Y)
out = dict(R1=R1, Xin=Xin, hx=hx, hy=hy)
for nm, E in (('drag', ad + wd), ('lift', al + wl)):
    E = np.nan_to_num(E); out['KE_'+nm] = O.Kop(b, E[0], E[1], 'div').norm()
print(json.dumps(out), flush=True)
