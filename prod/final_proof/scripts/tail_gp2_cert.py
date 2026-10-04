# 19_TAIL_GP2 -- certify q(k) <= qhat(K) for ALL k >= K (Lemma GP2, weight W, c_w = 1) in arb.
#   qhat(K) = G0 * P2* / (K Omega) + Cosc * P1* / sqrt(nu K Omega)
#   P_i* = max over c-intervals covering [0, c_K], c_K = C0 / (2 sqrt(nu K Omega)), of the arb UPPER bounds
#          of tail_gp2_arb.enclose(c_lo, c_hi, l_K), l_K = sqrt(nu/(K Omega)).
# Monotonicity in k is PROVED (19 Sec.4): every factor is non-increasing in k once the gamma-sup is over [0, gamma_K].
# Also prints the data constants  D_pt = P0*/(Omega sqrt K)  and  D_fl = P1*/sqrt(nu Omega).
# Usage (POD; ~10 s per c-interval at DC=0.001):
#   python3 tail_gp2_cert.py K OMEGA C0 G0 COSC [DC] [HABS]
#   e.g.  python3 tail_gp2_cert.py 300 0.45 1.5 2.5 0.25 0.001 0.02
import sys, time
from flint import arb, ctx
from tail_gp2_arb import enclose
ctx.prec = 128
nu = arb(2)/65
K, Om, C0, G0, Co = (arb(x) for x in sys.argv[1:6])
dc = float(sys.argv[6]) if len(sys.argv) > 6 else 0.001
hab = sys.argv[7] if len(sys.argv) > 7 else "0.02"
l = (nu/(K*Om)).sqrt()
cK = C0/(2*(nu*K*Om).sqrt())
cKf = float(cK.upper())
Pm = [arb(0), arb(0), arb(0)]
t = time.time(); c = 0.0
while c < cKf:
    cb = min(c + dc, cKf)
    P = enclose(repr(c), repr(cb), arb(l.upper()), habs=hab)
    for i in range(3):
        if P[i] > Pm[i] or not (P[i] < Pm[i]): Pm[i] = arb(max(P[i].upper(), Pm[i].upper()))
    c = cb
qm = G0*Pm[2]/(K*Om); qo = Co*Pm[1]/(nu*K*Om).sqrt()
print("K=%s Om=%s C0=%s G0=%s Cosc=%s  gamma_K<=%s  l_K=%s  dc=%g habs=%s  (%.0fs)" % (
      sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], (4*cK*cK).str(5), l.str(5), dc, hab, time.time()-t))
print("  P0*<=%s  P1*<=%s  P2*<=%s" % (Pm[0].str(6), Pm[1].str(6), Pm[2].str(6)))
print("  qhat_mean <= %s   qhat_osc <= %s   qhat <= %s   [valid for all k >= K]" % (
      arb(qm.upper()).str(5), arb(qo.upper()).str(5), arb((qm+qo).upper()).str(5)))
print("  data: D_pt = P0*/(Om sqrt K) <= %s   D_fl = P1*/sqrt(nu Om) <= %s" % (
      arb((Pm[0]/(Om*K.sqrt())).upper()).str(5), arb((Pm[1]/(nu*Om).sqrt()).upper()).str(5)))
