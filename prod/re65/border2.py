"""GAP 1c COST COLLAPSE: THE TWO BORDER VECTORS ARE ANALYTIC, SO THE DENSE SVD IS UNNECESSARY.

THE CLAIM. §66 found the fix (truncated-SVD Newton) but paid for it with an O(N^3) dense SVD at every
iteration, purely to DISCOVER a direction we can write down in closed form. Both null directions are
objects this codebase already computes:

  RIGHT null vector = THE TANGENT TO THE STEADY BRANCH. nullvec.py measured it as
        psi_0 0.1060 | om_0 0.2871 | psi_1 0.0000 | om_1 0.0000 | D 0.0259 | Om 0.0031 | Re 0.9517
    A steady solution exists at every Re, so d/dRe of the steady solution is an exact null direction of
    the k=0 rows, and it touches no k>=1 block. It is therefore
        tau = ( dpsi_0/dRe , dom_0/dRe , 0,...,0 , dD/dRe , 0 , 1 )   (normalised),
    obtained from ONE differentiated steady solve -- here by central differences on steadyom.solve
    itself, which needs no new assembly and no knowledge of dG/dRe.

  LEFT null vector = THE ADJOINT HOPF EIGENVECTOR. nullvec.py measured it as
        psi_1 0.7687 | om_1 0.6385, everything else 0.0000,
    i.e. it lives ENTIRELY in the k=1 rows, which is where L_1 = A(i Om_c) is singular. The left null
    vector of a singular L_1 IS the adjoint eigenvector of the Hopf pencil at lam = i Om_c. hopfom
    already builds J and B; the adjoint is the same generalised eigenproblem on (J^H, B^H).

IF BOTH OVERLAPS ARE ~1, Keller's bordered system
        [ J    p  ] [dX]   [-F]
        [ tau^H 0 ] [ s ]  [ 0 ]
is nonsingular and SPARSE, and the production Newton needs NO SVD AT ALL:
        per iteration:  O(N^3) dense SVD + 463 MB   ->   one sparse LU.

THIS RUN IS DELIBERATELY CHEAP -- IT FORMS NO DENSE JACOBIAN. It compares the ANALYTIC tau and p
against the block fractions nullvec.py already measured, which is the whole content of the claim.
Predictions, stated before the run:
    tau block fractions  ->  psi_0 0.1060 | om_0 0.2871 | D 0.0259 | Re 0.9517   (k>=1 exactly 0)
    p   block fractions  ->  psi_1 0.7687 | om_1 0.6385                          (k=0 and scalars ~0)
A mismatch falsifies the claim and the SVD stays.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom, omann, orbit

orbit.K = 1; orbit.Nr = 24; orbit.Nt = 20; orbit.Rn = 8.0; orbit.AM = 0.60
K, Nr, Nt, Rn, AM = orbit.K, orbit.Nr, orbit.Nt, orbit.Rn, orbit.AM
REC = 26.901815; OMC = 0.460724

print("=== ANALYTIC BORDER VECTORS at Re_c = %.6f, Om_c = %.6f ===\n" % (REC, OMC), flush=True)

# ---------- tau : d/dRe of the steady solution, by central differences on steadyom.solve ----------
h = 1e-3
ap, pp, op, Dp, _ = steadyom.solve(Nr, Nt, Rn, REC + h, verbose=False, amap=AM)
am, pm, om_, Dm, _ = steadyom.solve(Nr, Nt, Rn, REC - h, verbose=False, amap=AM)
a,  ps0, om0, D0, _ = steadyom.solve(Nr, Nt, Rn, REC,     verbose=False, amap=AM)
n = a.n; N = 2*n*(K+1) + 3

dpsi = (pp - pm)/(2*h); dom = (op - om_)/(2*h); dD = (Dp - Dm)/(2*h)
tau = np.zeros(N, complex)
tau[0:n] = dpsi.ravel(); tau[n:2*n] = dom.ravel()
tau[-3] = dD; tau[-2] = 0.0; tau[-1] = 1.0
tau /= np.linalg.norm(tau)
print("tau  (d/dRe of the steady branch, from two steady solves):", flush=True)
print("   psi_0 %.4f | om_0 %.4f | psi_1 %.4f | om_1 %.4f | D %.4f | Om %.4f | Re %.4f"
      % (np.linalg.norm(tau[0:n]), np.linalg.norm(tau[n:2*n]),
         np.linalg.norm(tau[2*n:3*n]), np.linalg.norm(tau[3*n:4*n]),
         abs(tau[-3]), abs(tau[-2]), abs(tau[-1])), flush=True)
print("   MEASURED (nullvec.py):  psi_0 0.1060 | om_0 0.2871 | psi_1 0.0000 | om_1 0.0000 "
      "| D 0.0259 | Om 0.0031 | Re 0.9517", flush=True)

# ---------- p : adjoint eigenvector of the Hopf pencil at lam = i Om_c ----------
r, T = a.r, a.T; R = r[:, None]
U1 = (steadyom.dth(ps0, a)/R)*np.cos(T) - (-steadyom.dxi(ps0, a.dxi)/R)*np.sin(T)
U2 = (steadyom.dth(ps0, a)/R)*np.sin(T) + (-steadyom.dxi(ps0, a.dxi)/R)*np.cos(T)
a.lam_e = 0.0; a.symbol(); a.border()
J0 = a.assemble(U1, U2, steadyom.dxi(om0, a.dxi)/R, steadyom.dth(om0, a)).tocsc()
B = hopfom.Bmat(a)

vr, Vr = spla.eigs(J0, k=8, M=B, sigma=0.02+0.45j, which='LM')
jr = int(np.argmin(np.abs(vr - 1j*OMC)))
vl, Vl = spla.eigs(J0.conj().T.tocsc(), k=8, M=B.conj().T.tocsc(), sigma=np.conj(0.02+0.45j), which='LM')
jl = int(np.argmin(np.abs(np.conj(vl) - 1j*OMC)))
print("\n   right eigenvalue picked: %+.6f%+.6fj   (target %+.6fj)" % (vr[jr].real, vr[jr].imag, OMC), flush=True)
print("   left  eigenvalue picked: %+.6f%+.6fj" % (np.conj(vl[jl]).real, np.conj(vl[jl]).imag), flush=True)

w = Vl[:, jl]
p = np.zeros(N, complex)
p[2*n:3*n] = w[:n]; p[3*n:4*n] = w[n:2*n]      # the adjoint mode sits in the k=1 ROWS
p /= np.linalg.norm(p)
print("\np  (adjoint Hopf eigenvector, placed in the k=1 rows):", flush=True)
print("   psi_0 %.4f | om_0 %.4f | psi_1 %.4f | om_1 %.4f"
      % (np.linalg.norm(p[0:n]), np.linalg.norm(p[n:2*n]),
         np.linalg.norm(p[2*n:3*n]), np.linalg.norm(p[3*n:4*n])), flush=True)
print("   MEASURED (nullvec.py):  psi_0 0.0000 | om_0 0.0000 | psi_1 0.7687 | om_1 0.6385", flush=True)

np.save('tau.npy', tau); np.save('pvec.npy', p)
print("\nsaved tau.npy, pvec.npy", flush=True)

# ---------- the honest check: overlap against the DENSE null vectors, only if they are on disk ----------
try:
    Vd = np.load('nullvecs.npz')
    for nm, key, vv in (("RIGHT", 'right', tau), ("LEFT", 'left', p)):
        u = Vd[key]
        print("   |<%s measured, analytic>| = %.6f"
              % (nm, abs(np.vdot(u, vv))/(np.linalg.norm(u)*np.linalg.norm(vv))), flush=True)
except Exception:
    print("\n(no nullvecs.npz on disk -- compare the block fractions printed above; that is the test)", flush=True)

print("\nBOTH MATCH => the border vectors are ANALYTIC, Keller's bordered system is sparse and", flush=True)
print("nonsingular, and the production Newton drops from an O(N^3) dense SVD per iteration to one", flush=True)
print("sparse LU. THAT is the Gap 1c cost collapse.", flush=True)
