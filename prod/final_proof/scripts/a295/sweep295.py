# 295: sensitivity of the exterior K* to the z_K Pi_1 split constant c_z (reuses sweep260 unchanged).
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.argv = ['sweep260', '0.4355']
import sweep260 as S
base = (5, 4.79775, 5, 1.36497, 1.412598)  # v67: DTN c1 (309); was 1.346475 (0F)
rows = {'241 lossy split c_z=249.5 (C2 all + c_ee)': base + (249.5, 12.0415),
        'CURRENT c_z=12.8852 arb (249) (C2 all + c_ee)': base + (12.8852, 12.0415),
        'c_z=10.7488 exact-dist (IND)': base + (10.7488, 12.0415),
        'c_z=0 (floor: z_K c-row inside rho_b free)': base + (0.0, 12.0415)}
for nm, v in rows.items():
    print(f"{nm}: xy<=2.5 {S.thresh(v,2.5,0.0):.4e} (W2) / {S.thresh(v,2.5,1.0):.4e} (W0)")
