"""Write the proof grid's collocation nodes (x, y) for FreeFEM to evaluate the orbit at.  Usage: python3 mknodes.py [N=72] [K=8]"""
import sys, os, numpy as np
sys.path.insert(0, os.environ.get("ORBIT_DIR", "/workspace/orbit65v5")); import spec_core
N = int(sys.argv[1]) if len(sys.argv) > 1 else 72; K = int(sys.argv[2]) if len(sys.argv) > 2 else 8
S = spec_core.Spec(N, N+1, K)
r = np.maximum(S.r[:, None], 1.0005)*np.ones_like(S.theta)       # wall nodes nudged off the polygonal cylinder (sag 2e-4)
X, Y = r*np.cos(S.theta), r*np.sin(S.theta)
with open("nodes.txt", "w") as f:
    f.write("%d\n" % X.size); np.savetxt(f, np.c_[X.ravel(), Y.ravel()], fmt="%.15e")
print("nodes.txt: %d nodes (N=%d, Np=%d), r in [%.4f, %.1f]" % (X.size, N, N+1, r.min(), r.max()))
