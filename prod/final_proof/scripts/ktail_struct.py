# 46_KTAIL_COST (3b): pod hours, dense vs structured (static-condensation) certinv, for K_tail options.
# Dense: h(n) = (n/3.8e4)^3 h/harm (02 v11 P10-3, 0.13 TF, 128 cores); mem 193 GB*(n/1e5)^2, cap 503 GB.
# Structured: per-harmonic figures of 47 §4 fine-element model (floor 2.6, sectors 5.5, ringF 18 h/harm),
#   N96 block from 38 §3 measured rate (2.1 h at 9e4, scaled ~n^1.5 -> 0.5 h at 3.8e4). Bracket x10 = referee
#   optimism factor on 33/38 models. Energy tail: no k-reduction -> K_tail * h. Harmonics k=0..K-1 (Fix(S) not used).
# K_E(G_tot) = (2 G_tot + C0 sqrt(2 G_tot/nu))/Omega  (47 §6(ii), half-margin, INDICATIVE).
# Usage: python3 ktail_struct.py
import math
nu, Om, C0 = 2/65, 0.42, 1.6
def KE(G): return (2*G + C0*math.sqrt(2*G/nu))/Om
blocks = {"N96 orbit block": (3.8e4, 0.5), "xbar floor": (3.5e5, 2.6),
          "energy sectors": (1.2e6, 5.5), "energy ringF": (5.1e6, 18.0)}
def dense(n): return (n/3.8e4)**3, 193*(n/1e5)**2
print("K_E(G_tot):", {G: round(KE(G)) for G in [2.5, 5.5, 8, 11.22, 15, 20]})
print("block           n      dense h/harm  mem GB  | struct h/harm")
for b, (n, s) in blocks.items():
    h, m = dense(n); print("%-15s %.1e  %10.3g  %7.3g%s | %g" % (b, n, h, m, "" if m <= 503 else " X", s))
import sys
Ks = [int(x) for x in sys.argv[1:]] or [100, 130, 287, 571, 680, 920, 2080, 3830]
print("K_tail | struct: floor  sectors  ringF (x10 bracket on sectors) | dense: N96 floor")
for K in Ks:
    print("%6d | %8.3g %8.3g %8.3g (%.2g) | %8.3g %8.3g" % (K, K*2.6, K*5.5, K*18, K*55, K*dense(3.8e4)[0], K*dense(3.5e5)[0]))
