# asm_r7_gauge_rows: the psi boundary and far-field rows, gauge and circulation (ASSEMBLY team)

Source: omann.Ann.assemble (read only), as used by phase_jac.py for the k0=4 ladder (64x32, R=100, a=0.75, h=dxi=ln(100)/63=0.07310).
In phase_jac every harmonic block k in -3..3 is omann.assemble(lam_e = i k Om), plus the Adv[m] couplings (vorticity rows only) and the border.

## 1. Exact rows, for every harmonic k (identical in form for all k)
Index i = radial (xi = ln r, i=0 is the wall r=1, i=Nr-1 is r=R=100), j = phi node.
- R1 wall psi (i=0): `psi_k(0,j) = 0`. Identity row, coefficient 1. No other entries, no k dependence.
- R2 Woods wall omega (i=0): `om(0,j) + 0.5 e^{2h} om(1,j) + (3/h^2) psi(1,j) = 0`. This is where no-slip psi_r=0 enters. 3/h^2 = 561.
- R3 far psi (i=Nr-1): `(3 psi_N - 4 psi_{N-1} + psi_{N-2})/(2h) + sum_jj Lam[j,jj] psi(N,jj) - R s_src[j] D = 0`.
  Lam = |m| in theta-Fourier (exact, dense). The D column exists only in the k=0 block (col 2n); for k != 0 the block is cut to [:2n,:2n], so the D term is dropped there.
  Lam annihilates constants: max|Lam 1| = 4.5e-13 (checked). So on the theta-mean the far row is exactly `psi_xi(R) = 0` (one-sided, 2nd order).
- R4 far omega (i=Nr-1): the Robin/DtN row multiplied by rs = 1/(1-q2(k)). Measured |rs|: k=0 in [4.0e-4, 1.0]; k=1 in [4.0e-4, 2.6e-2]; k=3 in [4.0e-4, 8.7e-3].
- Interior psi rows: r^2-scaled, `psi_xixi + psi_thth + r^2 om = 0` (diagonal about 2/h^2 = 374).
- Row 2n (k=0 only): drag row, uses omega only.
- The Adv[m] off-diagonal blocks put entries only in omega rows. They touch psi only through derivatives (xi and theta differences) of psi.

## 2. Theorem G (PROVED, from the row structure alone)
Let G_k = { psi = alpha + beta xi on the theta-mean, om = 0 } in block k. This is the full span of the continuum gauge direction (psi+c) and the circulation direction (psi ~ log r).
(a) The constant is STRUCTURALLY fixed. Row R1 is an identity row with weight 1, applied to every node of every harmonic. Compare this with a far-field row of small weight, which would fix it only weakly. Applied to psi = c: Laplacian rows give 0, far row gives 0 (Lam 1 = 0 and the difference of a constant is 0), omega rows give 0 (only differences of psi), R1 gives c at Nt rows, R2 gives 561c at Nt rows. Therefore |J c1|/|c1| >= sqrt(Nt/n)*sqrt(1+561^2) > 70.
(b) Circulation is also fixed with weight O(1). Take psi = beta xi. Central and one-sided differences are exact on linear functions, so the Laplacian rows give 0 and R3 gives exactly beta at each of the Nt far nodes. So in block k the circulation at r=R is pinned by R3 with weight 1. It is not a free or weakly fixed mode. (Physically the row imposes Gamma_R = 0 on the mean mode. ASSEMBLY_LOG N2 already notes this as a modelling (Y0/D3) term for odd k, not a kernel. The odd-k data have mean psi_xi(R) = 2.1e-5 (k=1) and 5.8e-9 (k=3), which are truncation residuals of that row.)
(c) Joint bound on G_k. Using only the R1 and R3 rows: |J g|^2 >= Nt(alpha^2 + beta^2). Also |g|^2 = Nt sum_i (alpha + beta xi_i)^2 <= 2 Nt Nr (alpha^2 + beta^2 xi_R^2) with xi_R = 4.605.
  So sigma_min(J restricted to G_k) >= 1/sqrt(2 Nr (1 + xi_R^2)) = 1/sqrt(128*22.2) = 0.0188, in every block k.
  This is 3.7e5 times sigma_min = 5.07e-8.
(d) Consequence. If a unit singular vector v with |Jv| = 5.07e-8 is split as v = g + w with g in the span of all G_k, then 0.0188|g| <= 5.07e-8 + |J||w| = 5.07e-8 + 8.83e3|w|. So the projection onto gauge and circulation can be large only if the part outside G_k (the omega and non-mean psi components) is itself a near-kernel. In words, the near-kernel is NOT a weakly fixed gauge or a circulation mode. No row in the psi gauge or circulation subspace has a weight below 1. The weakly-fixed mechanism in ASSEMBLY_LOG E1 needs a fixing row of weight about 5e-8, and no such psi row exists.
  Status: (a) to (c) are PROVED by exact row algebra. (d) rules out the mechanism. It does not identify the 5.07e-8 vector.

## 3. Where small weights DO exist (ESTIMATED, a lead, not a proof)
The only rows with small weights are R4. The far omega rows are multiplied by rs, with |rs| down to 4.0e-4 upstream for all k and at most 2.6e-2 for k != 0. Interior omega rows near r=R have scale nu/(r^2 h^2) = 7.5e-4. Interior psi rows have scale 374. So the raw sigma_min mixes row scalings across about 6 decades: 4e-4 * 7.5e-4 is about 3e-7, which is the size of the 1.8e-7 and 5e-8 values. This supports the E2 reading that the raw sigmas are scale-dependent and should be equilibrated before we interpret them. It is not a gauge.

## 4. Row weights for the NK norm (recommendation)
- R1 (wall psi) and R3 (far psi): keep weight 1 as written. Their residual on the orbit is structurally 0: wall max|psi_k| < 3e-36 for every k. R3 is 0 for k=0 and k=2, and a truncation residual for odd k (see 2(b)).
  Do NOT downweight either row. A weight eps would create exactly the weakly-fixed near-kernel, with sigma about eps * 0.0188.
- In the Y-norm, measure the R1 and R3 residuals in sup norm per node, in psi units (R1) and psi_xi units (R3). R3 is a Gamma/(2 pi) unit for the mean mode.
- R2: weight h^2/3, which brings its psi coefficient to 1 and its omega coefficients to h^2/3 = 1.8e-3. This is optional and only changes the conditioning.
- R4 (far omega): state explicitly that the row is multiplied by rs. Either divide it back out (weight 1/rs, capped) or keep rs and account for |rs|^-1 <= 2.5e3 in the bound on the inverse. The factor 2.5e3 must appear in the NK Z-bound whichever you choose.

## What remains
- Identify the 5.07e-8 vector. Compare its equilibrated or pencil value (ASSEMBLY_LOG E2) with sigma_min after the row scaling in section 4. This needs a run. No MORNING_RUNS entry is proposed, because I am not certain it closes the gap: it might only reclassify the value.
