# 357: exact operator norm of P_perp (flux split of 288/293) on X = L2_w(odd), half-line w-norm, r8c hybrid weight (arb).
#   P_perp v = v - (f(v)/f(G')) G',  f(v) = int_R eta v = <v, 2 eta/w>_{w,half} (odd v),  f(G') = -2 sqrt(pi),  L G' = 0.
#   Rank-one oblique projection (nontrivial): ||I - P|| = ||P|| = ||G'||_w ||2eta/w||_w / |f(G')| = ||G'||_w sqrt(psn)/sqrt(pi)  (= 1/cos angle(G', eta/w)).
#   Pure Gaussian w = e^{eta^2/4}: G' = -(eta/2)/w is parallel to eta/w  =>  exactly 1 (orthogonal).  Run (from scripts/):
#   OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=0.001,1.47 R0V=300 python3 a357/pperp357.py
import runpy, io, contextlib
from flint import arb
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    ns = runpy.run_path('/root/cyl/prod/final_proof/scripts/a288/fluxgap.py')
psn, nG1, spi = ns['psn'], ns['nG1'], ns['M'].spi
pi_perp = nG1*psn.sqrt()/spi
print('psn %s  ||G\'||_w %s  ||P_perp|| = %s  (upper %.8f)' % (psn.str(10), nG1.str(10), pi_perp.str(10), float(pi_perp.upper())))
