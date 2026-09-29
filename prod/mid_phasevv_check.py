# mid-phase-VV sanity check (toy, Euclidean, <1 s). NOT a certificate.
# Checks: (1) unbordered delta_V >= |P_V v|/|M_VV P_V v| blows up as eps->0 (near-kernel v);
# (2) bordered block delta_B <= beta*/(1-beta* p), p=|C_VT D_TT^-1 C_TV|, q_B<1 iff-ish beta* p<1/2;
# (3) phase row supported in V => eta unchanged.
import numpy as np
rng=np.random.default_rng(0); n,m=12,30; N=n+m
for eps in [1e-2,1e-4,1e-6]:
    c=0.05; A=np.zeros((N,N)); A[:n,:n]=rng.standard_normal((n,n)); A[n:,n:]=20*np.eye(m)+rng.standard_normal((m,m))
    A[:n,n:]=c*rng.standard_normal((n,m)); A[n:,:n]=c*rng.standard_normal((m,n))
    v=rng.standard_normal(N); v[n:]*=0.02; v/=np.linalg.norm(v); u=rng.standard_normal(N); u/=np.linalg.norm(u)
    A=A-np.outer(A@v,v)+eps*np.outer(u,v)   # A v = eps*u (near-kernel = orbit direction)
    b=rng.standard_normal(N); b[n:]*=0.05   # Omega column, small T-part
    phi=np.zeros(N); phi[:n]=v[:n]            # phase row supported in V
    B=np.zeros((N+1,N+1)); B[:N,:N]=A; B[:N,N]=b; B[N,:N]=phi
    idxV=list(range(n))+[N]; idxT=list(range(n,N))
    M=A[:n,:n]; dV=1/np.linalg.svd(M,compute_uv=False)[-1]
    MB=B[np.ix_(idxV,idxV)]; dB=1/np.linalg.svd(MB,compute_uv=False)[-1]
    CVT=B[np.ix_(idxV,idxT)]; CTV=B[np.ix_(idxT,idxV)]; DTT=B[np.ix_(idxT,idxT)]
    eta=np.linalg.norm(CVT@np.linalg.inv(DTT),2); gam=np.linalg.norm(CTV,2)
    p=np.linalg.norm(CVT@np.linalg.inv(DTT)@CTV,2); bstar=np.linalg.norm(np.linalg.inv(B),2)
    lowV=np.linalg.norm(v[:n])/np.linalg.norm(M@v[:n])
    print(f"eps={eps:.0e} dV={dV:.3e} (lower bd {lowV:.3e}) dB={dB:.3f} beta*={bstar:.3f} "
          f"p={p:.3e} bound={bstar/(1-bstar*p) if bstar*p<1 else np.inf:.3f} qB={dB*eta*gam:.3f} "
          f"etaVT_rows_only={np.linalg.norm(A[:n,n:]@np.linalg.inv(DTT),2)/eta:.3f}")
