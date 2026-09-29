# 46_KTAIL_COST (3): pod-hours for certified per-harmonic blocks 0 <= k < K_tail (certinv dense model, 02 v11 P10-3).
#   h(n) = 1.0 * (n/n0)^3 hours, n0 = 4*96*97 = 37248 (ledger: ~1 h/harmonic at N96/Np97, 0.13 TF, 128 cores).
#   memory: 193 GB at n=1e5 (ledger), scaling n^2 -> pod cap 503 GB => n_max ~ 1.6e5 dense.
#   Fix(S): S = reflection x half-period shift acts inside each harmonic as (-1)^k * reflection -> n -> n/2, cost /8.
#   Resolution growth (INDICATIVE): wall layer d_k ~ k^-1/2 and angular content ~ s_k ~ k^1/2 => n(k) = n0 * max(1, k/k_res).
# Usage: python3 ktail_cost.py
import math
n0 = 4*96*97; NMAX = 1e5*math.sqrt(503/193)
def hours(K, fixs, kres):
    tot = 0.0; nmax = 0
    for k in range(K):
        n = n0*max(1.0, k/kres) if kres else n0
        if fixs: n /= 2
        nmax = max(nmax, n); tot += (n/n0)**3
    return tot, nmax
Ks = [287, 377, 473, 571, 680, 900, 1300, 2000, 2500, 3000, 4000]
print("n0=%d  n_max(dense, 503 GB)=%.2g" % (n0, NMAX))
print(" K_tail | fixed-n: full  Fix(S) | k_res=300: full  Fix(S) [n_max] | k_res=100: full  Fix(S) [n_max]")
for K in Ks:
    a = hours(K, 0, None)[0]; b = hours(K, 1, None)[0]
    c, cn = hours(K, 0, 300); d, dn = hours(K, 1, 300); e, en = hours(K, 0, 100); f, fn = hours(K, 1, 100)
    flag = lambda n: "" if n <= NMAX else "*"
    print(" %6d | %7.0f %7.0f | %8.0f %7.0f [%.1e%s] | %8.3g %8.3g [%.1e%s]" % (K, a, b, c, d, dn, flag(dn), e, f, fn, flag(fn)))
print("* = largest Fix(S) block exceeds dense 503 GB cap (needs condensation/out-of-core); hours are serial pod hours")
