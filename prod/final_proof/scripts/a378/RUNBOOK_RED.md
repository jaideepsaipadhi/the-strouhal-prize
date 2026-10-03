# Hybrid (frozen-scale Hermite) outer zone — production runbook (a378)

What it is: gal unchanged; a linear map x = Q y on gal's (zone-)packed unknowns. Inner dofs (touching r < r_d): Fourier band |m| ≤ M_in.
Outer dofs: frozen hybrid columns (8 Fourier + n Hermite in z = 2√r_e sin(θ/2)/(s√ν) + erf column) of the supporting outer element(s).
Residual and Jacobian are gal's own (F_red = Qᵀ F(Q y), J_red = Qᵀ J Q). PC: per harmonic k, sparse LU of Wᴴ B_k W
(B_k = gal_jac k-diagonal Oseen block + DtN closure rows).

Validated locally (R = 100, 8,6,320,2, zone Z~31.7:24, n 12): round trip exact; J_red vs FD 6e-14; zone vs non-zone F_red agree 1.8e-8 (rel);
PC: GMRES 1e-8 in 59 its; Newton from an R300→R100 transferred seed: 1.9e3 → … → 2e-11, Ω 0.44150989 (quadratic tail).

## Production (pod)
    cd /workspace/cyl/prod/final_proof/scripts/a378
    GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_GRADE=8,4.5,40,11 OMP_NUM_THREADS=14 nohup python3 -u prod_red.py \
      /workspace/R300_orbit_23_14_128_8.npz 23,14,128,8 8,14,1280,8,L0,G8:4.5:40:11,Z~61.67:256 61.67 256 70 0.7 \
      /workspace/R300_red.npz > /workspace/prod_red.log 2>&1 &
    tail -5 /workspace/prod_red.log
- The script aborts at start if the frozen columns are not resolved at band M (truncation > 1e-9): then raise 1280 → 1600.
- Estimates (IND): PC memory ≈ inner Fourier zone at M_in 256 (≈ 20 GB, as the zone model) + outer element blocks (< 2 GB/k);
  residual ≈ 5–15 s (outer elements evaluated at band M); GMRES ≈ 160 its/step ⇒ ≈ 30–45 min per Newton step; 5–8 steps.
- Converged when |F_red| < 1e-11 (TOL env). Output npz has y (reduced), x (gal zone-packed) and the basis parameters.
- Afterwards: strong residual per element via def350 (zone-aware) on x, and the orbit-side numbers as before.
Known limits: (1) the local test orbit is under-resolved everywhere (inner M_in 24, 8 radial elements), so it validates the machinery,
not the 1e-9 accuracy — that is measured on the production orbit; (2) the reduced PC needs ~160 GMRES its (vs gal's full PC) — fine at
this size, watch it at production; (3) GAL_PC_* env knobs of gal_newton are not used here.
