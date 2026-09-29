# 44 §6: sigma*/target arithmetic (24 §3; 43 wall claim).  Usage: python3 brow_target.py
L0, L1 = 299.667, 286.963
def tgt(E, B, D=0.0):
    W = max(E, D)                      # sigma-independent part of ||A|| (e-block, d-half wall block)
    # min_sigma (L0 + L1/sigma) max(W, sigma B)^2  ->  sigma = W/B :  L0 W^2 + L1 B W
    v = L0*W*W + L1*B*W
    return W/B, L0 + L1*B/W, v, 1/(2*v)
rows = [
 ("39/RC-28 valid headline (m-slot b 7.63e4, B_int 1.12e3)", 4.68e3, 1.12e3 + 7.63e4, 0),
 ("39 worst (24 near-wall 6.34e3 + 7.63e4)", 4.68e3, 6.34e3 + 7.63e4, 0),
]
import sys
bm = float(sys.argv[1]) if len(sys.argv) > 1 else 6.0e3
bg = float(sys.argv[2]) if len(sys.argv) > 2 else 1.3e3
Bi = 1.13e3; Bnw = 6.34e3*1.13/1.12
rows += [
 ("44: B_int(0.42) + b_wall(m)", 4.68e3, Bi + bm, 0),
 ("44: 24 near-wall (rescaled) + b_wall(m)", 4.68e3, Bnw + bm, 0),
 ("44 + 43 e-block 1.56e3, d-half wall 2.14e3: B_int + b(m)", 1.56e3, Bi + bm, 2.14e3),
 ("44 + 43, near-wall + b(m)", 1.56e3, Bnw + bm, 2.14e3),
]
print("b_wall(m) = %.3g, b_wall(G) = %.3g" % (bm, bg))
for name, E, B, D in rows:
    sg, lip, v, t = tgt(E, B, D)
    print("%-62s E=%.3g D=%.3g B=%.4g sigma*=%.3f Lip=%.1f  L0W^2+L1BW=%.3g  target=%.2e" % (name, E, D, B, sg, lip, v, t))
