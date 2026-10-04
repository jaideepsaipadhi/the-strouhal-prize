# 46_KTAIL_COST (1): K_GP(q_t) of 19 (GP2-q) with realistic G0 >= sup|tau_0|. Float, INDICATIVE (CS majorant, 12-pt gamma grid).
# Usage: python3 ktail_gp.py [Omega] [C0] [Cosc]
import sys
from tail_gp2_float import KGP
Om = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
C0 = float(sys.argv[2]) if len(sys.argv) > 2 else 1.5
Co = float(sys.argv[3]) if len(sys.argv) > 3 else 0.25
print("Omega=%.2f C0=%.2f Cosc_W=%.2f" % (Om, C0, Co))
print("  G0   | K_GP(q<=1/2) | K_GP(q<=1)")
for G0 in [2.5, 5.0, 8.0, 11.22, 15.0]:
    print(" %5.2f | %10.0f   | %8.0f" % (G0, KGP(0.5, Om, C0, G0, Co), KGP(1.0, Om, C0, G0, Co)))
