"""D3-q: measure the cut-off error directly. Grids share EXACTLY the same radial nodes (common h), so
D = P_small (T_big^{-1} E - T_small^{-1}) is the exact effect of the true base flow in the shell (R_s, R_b)
on the interior solution operator (discrete). In the certified norms: data psi rows x1, om rows x W^-4;
output psi/r, om x W^a (a=1 for k=0, a=2 for k>=1). eta_shell ~ ||D|| / ||T_small^{-1}||."""
import sys, numpy as np, steadyom, d5fast
Nt, Re, Om = 48, 46.367, 0.35660
k = int(sys.argv[1]); a_out = 1.0 if k == 0 else 2.0
h = np.log(200.0)/72
def dense_inv(Nr):
    Rn = float(np.exp(h*(Nr-1)))
    A = d5fast.J_at(Nr, Nt, Rn, Re, 1j*k*Om).toarray()
    if k == 0: A = A.real
    ann = steadyom.omann.Ann(Nr, Nt, Rn, 2/Re, 0.0, a=0.75)
    return Rn, np.linalg.inv(A), ann
def scal(ann, Nr, n):
    r = np.repeat(ann.r, Nt); x1 = r*np.cos(np.tile(ann.th, Nr)); W = np.sqrt(1+r)*np.sqrt(1+r-x1)
    return np.concatenate([1/r, W**a_out, [1.0]]), np.concatenate([np.ones(n), W**-4.0, [1.0]])
pairs = [(int(x), int(y)) for x, y in (p.split(':') for p in sys.argv[2].split(','))]
for Ns, Nb in pairs:
    Rs, Ais, anns = dense_inv(Ns); Rb, Aib, annb = dense_inv(Nb)
    ns, nb = Ns*Nt, Nb*Nt
    # small-grid index -> big-grid index (same (i,j) node, same field), D row maps to D row
    def big(idx):
        idx = np.asarray(idx); f = idx // ns; loc = idx % ns
        out = f*nb + loc; out[idx == 2*ns] = 2*nb; return out
    allS = np.arange(2*ns + 1)
    rows = allS                                                    # outputs: every small-grid unknown
    ii = (allS % ns) // Nt
    cols = allS[(ii < Ns-1) | (allS == 2*ns)]                      # data: all rows except the small grid's outer BC rows
    cols = cols[~((cols < ns) & (ii[cols] == 0))]                  # P: drop exact psi-wall rows
    so, sd = scal(anns, Ns, ns)
    Ts = Ais[np.ix_(rows, cols)]; Tb = Aib[np.ix_(big(rows), big(cols))]
    Dm = (so[rows, None]*(Tb - Ts))*sd[None, cols]
    bs = np.abs(so[rows, None]*Ts*sd[None, cols]).sum(1).max()
    dn = np.abs(Dm).sum(1).max()
    rr = anns.r[ii[rows]]; rs_ = np.abs(Dm).sum(1)
    for frac in (0.25, 0.5, 0.75, 1.0):
        m = rr <= frac*Rs + 1e-9
        j = np.argmax(np.where(m, rs_, -1)); fld = ['psi/r','om','D'][min(rows[j]//ns,2)]
        print("     outputs r<=%.2fR: ||D|| = %.3e (worst %s at r=%.1f, theta idx %d)" % (frac, rs_[m].max(), fld, rr[j], rows[j] % Nt), flush=True)
    jc = np.argmax(rs_); dc = np.abs(Dm[jc]); cr = anns.r[ii[cols]]
    print("     worst row data mass by source radius: r<R/2 %.2e, R/2..0.9R %.2e, >0.9R %.2e" % (dc[cr < Rs/2].sum(), dc[(cr >= Rs/2) & (cr < .9*Rs)].sum(), dc[cr >= .9*Rs].sum()))
    print("k=%d  shell R %.1f -> %.1f : ||T_s^-1|| = %.2f   ||D|| = %.3e   eta_shell ~ %.3e" % (k, Rs, Rb, bs, dn, dn/bs), flush=True)
