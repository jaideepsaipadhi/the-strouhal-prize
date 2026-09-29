import sys, time, resource, numpy as np, scipy.sparse.linalg as spla, ccert
k0=int(sys.argv[1]); a,X,phi,Om,Re=ccert.setup()
J,SX,SY,off,dF=ccert.build(a,X,phi,Om,k0)
for spec in sys.argv[2:]:
    t=time.time(); lu=spla.splu(J.tocsc(),permc_spec=spec)
    print(spec,"nnzLU=%d  %.1fs  maxrss %.0f MB"%(lu.L.nnz+lu.U.nnz,time.time()-t,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e3),flush=True); del lu
