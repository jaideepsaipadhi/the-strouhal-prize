"""Pod cost model for certifying ||E^p||_X column-by-column (48_D2_EP section 4).
usage: python3 d2p_cost.py [nk=9e4] [K=25] [nnzf=1.1e9] [nnzL=5.4e8] [workers=64]
Rate: certinv's measured 2.5e-9 core-s per nnz per column (38 section 3).  One application of E_DEF to a full-size vector
= 2 BJ sweeps (K+1 block solves each) + 1 J-matvec (pseudo-spectral, ~ (K+1) block-nnz) + rank-m (negligible);
p applications per column; columns = all (K+1) n_k, or only the low-k columns q <= kc (k-split, needs a separate bound for q > kc)."""
import sys
a = [float(v) for v in sys.argv[1:]] + [None]*5
nk = a[0] or 9e4; K = int(a[1] or 25); nnzf = a[2] or 1.1e9; nnzL = a[3] or 5.4e8; W = a[4] or 64
rate = 2.5e-9
per_apply = (K+1)*(2*nnzf + nnzL)*rate                 # core-s per column per E application
certinv_total = (K+1)*nk*(nnzf + 2*nnzL)*rate          # all per-harmonic block-inverse certificates (38), core-s
print("nk=%.0e K=%d  per-column E apply %.0f core-s;  all certinv blocks: %.0f core-h (%.0f h wall @%d)" % (
      nk, K, per_apply, certinv_total/3600, certinv_total/3600/W, W))
print("  p   columns        core-h        wall-h@%d   wall-days   x certinv" % W)
for p in (1, 2, 4, 8):
    for kc, lab in ((K, 'all'), (3, 'q<=3')):
        cols = (kc+1)*nk
        ch = p*cols*per_apply/3600
        print("  %-2d  %-5s %.1e   %.2e      %.2e    %.1f      %.0f" % (p, lab, cols, ch, ch/W, ch/W/24, ch*3600/certinv_total))
