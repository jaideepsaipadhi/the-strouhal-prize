# 45 §4.3: harmonic-mixing spot checks (source k' = K*sp^2, all intermediate/output k = K*sf^2). FLOAT, INDICATIVE.  ~3 min
import sys; sys.argv = [sys.argv[0], '0.42']
import gpw_expand as E
for K, G in [(287, 2.0), (900, 11.22)]:
    for sf, sp in [(1, 1), (1, 1.4142), (1, 3.1623), (1.4142, 1.4142)]:
        o = E.best_dq(K, G, tds=(1e9,), s_fac=sf, sp_fac=sp)
        print("K=%d G=%.2f  k/K=%.0f k'/K=%.0f  dq=%.4g (N=%d)" % (K, G, sf*sf, sp*sp, o['dq'], o['N']), flush=True)
