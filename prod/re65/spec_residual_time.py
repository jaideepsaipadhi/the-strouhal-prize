import time, numpy as np, spec_residual as SR
rng = np.random.default_rng(0); G = SR.Metric()
for (K, J, M) in ((2, 16, 12), (3, 24, 16)):
    C = lambda: rng.standard_normal((2*K+1, J, 2*M+1))*0.5**np.arange(J)[None, :, None]
    t = time.time(); HF, HG, *_ = SR.exact_residual(G, C()+0j, C()+0j, 0.38, 50.0); te = time.time()-t
    t = time.time(); SR.cell_sup_bound(G, HF, np.zeros(HF.shape[0]), 1.0, ns=256, nph=512); tb = time.time()-t
    print(K, J, M, "unknowns/field", (2*K+1)*J*(2*M+1), "exact %.1fs bound %.1fs" % (te, tb), flush=True)
