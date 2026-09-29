"""48_D2_EP sections 2-3: routes (i') non-diagonal similarity, (ii) error amplification of certified products, (iii) low-rank/Schur
splittings, on a dense E saved by  SAVE=<f>.npz d2p_measure.py ...      usage: python3 d2p_lowrank.py E.npz [pmax=8]
All norms 2-norm on core variables (X-proxy tracks it within ~80x, see d2p_measure logs)."""
import sys, numpy as np
Z = np.load(sys.argv[1]); E = Z['E']; Jb = Z['Jb']; off, sz, n = Z['off'], Z['sz'], int(Z['n']); Nn = E.shape[0]
pmax = int(sys.argv[2]) if len(sys.argv) > 2 else 8; K = len(off)-1
n2 = lambda A: np.linalg.norm(A, 2)
Ep = [np.eye(Nn)]
for p in range(pmax): Ep.append(E @ Ep[-1])
nE = np.array([n2(A) for A in Ep]); print("Nn=%d  ||E^p||_2 p=0..%d: %s" % (Nn, pmax, " ".join("%.2e" % v for v in nE)))
print("rho(E)=%.4f" % np.abs(np.linalg.eigvals(E)).max())

# ---------- (i') similarity frames -----------------------------------------------------------------------------------
Pb = Jb.copy()
for k in range(K+1):
    for q in range(K+1):
        if k != q: Pb[off[k]:off[k]+sz[k], off[q]:off[q]+sz[q]] = 0
r = 1/np.abs(Jb).max(1)
frames = {'P (BJ)': Pb, 'J': Jb, 'rowscaled J': r[:, None]*Jb}
for nm, S in (frames.items() if __import__('os').environ.get('FRAMES') else []):
    Si = np.linalg.inv(S); c = n2(S)*n2(Si)
    print("[frame %-12s] cond=%.1e  ||S E^p S^-1||_2 p=1..%d: %s" % (nm, c, pmax, " ".join("%.2e" % n2(S @ A @ Si) for A in Ep[1:])))
# Cyclic frames of E = G (I-Pi) G: same spectrum, different transient. (I - Pi) G^2 is the 'post-coarse' iterate.
# (not reconstructible from E alone; the P/J frames above are the cheap-to-state ones)

# ---------- (ii) amplification of per-application errors ---------------------------------------------------------------
# computed Y_p = fl(E Y_{p-1}) with per-apply error <= delta ||Y_{p-1}||  =>  ||E^p - Y_p|| <= delta sum_j ||E^{p-j}|| ||E^{j-1}|| (1st order)
print("\n(ii) amplification a_p = sum_{j=1..p} ||E^{p-j}|| ||E^{j-1}||  (required per-apply relative accuracy ~ (1-||E^p||)/a_p):")
for p in range(1, pmax+1):
    a = sum(nE[p-j]*nE[j-1] for j in range(1, p+1)); print("   p=%d  a_p=%.2e  delta_req=%.1e" % (p, a, max(1-nE[p], 1e-3)/a))

# ---------- (iii) low-rank + remainder: E^p = R^p + sum_j E^j L R^{p-1-j},  L = U W^T -----------------------------------
U_, s_, Vt = np.linalg.svd(E)
print("\n(iii-a) singular values of E: s_1=%.2e  first r with s_{r+1}<1: %d of %d (%.1f%%)" % (s_[0], (s_ >= 1).sum(), Nn, 100*(s_ >= 1).sum()/Nn))
print("   r    ||R||    ||R^p||_2 (p=2,4,6,8)                         bound B_p (p=4,6,8)            [cost: r*p E-applies + R certificate]")
for rr in (8, 32, 128):
    if rr >= Nn: break
    U = U_[:, :rr]*s_[:rr]; W = Vt[:rr].T; R = E - U @ W.T
    Rp = [np.eye(Nn)]
    for p in range(pmax): Rp.append(R @ Rp[-1])
    nR = [n2(A) for A in Rp]
    EU = [n2(A @ U) for A in Ep]; WR = [n2(W.T @ A) for A in Rp]
    B = lambda p: nR[p] + sum(EU[j]*WR[p-1-j] for j in range(p))
    print("  %-4d %.2e  %s    %s" % (rr, nR[1], " ".join("%.2e" % nR[p] for p in (2, 4, 6, 8) if p <= pmax),
          " ".join("%.2e" % B(p) for p in (4, 6, 8) if p <= pmax)), flush=True)

# ---------- (iii-b) harmonic block-diagonal part R_d and off-diagonal coupling C = E - R_d -------------------------------
blk = [np.r_[np.arange(off[k], off[k]+sz[k]), np.arange(n, Nn) if k == 0 else []].astype(int) for k in range(K+1)]
Rd = np.zeros_like(E)
for b in blk: Rd[np.ix_(b, b)] = E[np.ix_(b, b)]
C = E - Rd; sc = np.linalg.svd(C, compute_uv=False)
print("\n(iii-b) block-diag part: ||Rd||=%.2e rho(Rd)=%.3f ; coupling ||C||=%.2e, numerical rank of C at 1e-3*s1: %d, at s>1: %d" % (
      n2(Rd), np.abs(np.linalg.eigvals(Rd)).max(), sc[0], (sc > 1e-3*sc[0]).sum(), (sc > 1).sum()))
# ---------- (iii-c) E^p itself: effective rank (what a certified low-rank factorisation of E^p would need) -------------------
for p in (4, 6, 8):
    if p <= pmax:
        sv = np.linalg.svd(Ep[p], compute_uv=False)
        print("   E^%d: s1=%.2e  #s>1e-2: %d  #s>1e-4: %d  #s>1e-8: %d" % (p, sv[0], (sv > 1e-2).sum(), (sv > 1e-4).sum(), (sv > 1e-8).sum()))
# where does the column mass of E^p sit (k-split): 2-norm of column block q of E^p
for p in (1, 6, 8):
    if p <= pmax: print("   ||E^%d[:, block q]||_2, q=0..K: %s" % (p, " ".join("%.2e" % n2(Ep[p][:, b]) for b in blk)))
