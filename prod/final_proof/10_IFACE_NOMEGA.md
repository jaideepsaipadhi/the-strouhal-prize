# 10 — IFACE-ROWS and N4-Ω: the x̄-free parts (2026-09-26)

Sources read: 02, 01, REFEREE_LOG (last sections), mid_bmirrow_ROWS, ASM_DTNL1, ASM_DTNM1, ASM_REWT, ASM_OMCOL, A1A2A4B3, spec_core.py (symbol, ring_m, _ringsym, wake_Cm, resid ring rows), spec_pc._wake_C, omann.mu_of, ASM_THEOREM §§2–3, 8, 10.
Computations: `final_proof/scripts/iface_nomega.py` (float, 8.5 s) and a 30 s T-convergence check of wake_Cm. Every number marked (F) is a floating evaluation of the implemented formulas: INDICATIVE, not interval.
Parameters: Re = 65, ν = 2/65, R = Rn = 100. Ring map a_L = 1 − δ(L) = 0.937183 (DCHEB), η = 1 − a_L² = 0.12169, η^{-1/4} = 1.6931.
Ω window: St ∈ [0.144, 0.166], so Ω = πSt ∈ [0.4524, 0.5215].

**Erratum to mid_bmirrow_ROWS.** mid_bmirrow used δ_R = ¼R^{-1/2} = 0.025 at the ring, but spec_core uses δ(L) = 0.0628. So η^{-1/4} is 1.693, not 2.12, and every mid_bmirrow constant that uses I3 or I5s must be recomputed with a = 0.93718. mid_bmirrow also used ν = 0.04. Status: correction, (F).

---

## (A) IFACE-ROWS

### A.1 Exact relation between the implemented rows and the conormal/DtN condition [PROVED, given local H² of ω^f near Γ, as in mid_bmirrow]

Split the true exterior vorticity as ω = ω^h + ω^f:
- ω^h is the homogeneous exterior solution with trace ω|_Γ, so ∂_r ω^h = Λ_k ω|_Γ exactly;
- ω^f is the forced solution, with (ikΩ + ∂₁ − νΔ)ω^f = ∇·F in E = {r > R} and ω^f|_Γ = 0.

For the uniform-Oseen exterior operator, F = −ũω, where ũ = u − e₁ (ũ_r = R^{-1}∂_θψ̃ with ψ̃ = ψ − r sin θ). If Theorem M uses a different splitting, F is "everything that is not in the operator defining Λ_k".

Theorem M controls the weak functional Φ(g) = −R∮(ν∂_rω^f + F_r) ḡ dθ. The true solution satisfies, pointwise on Γ,

  ω_ξ = RΛ_k ω + R∂_r ω^f = RΛ_k ω + (R/ν)·N − (R/ν)F_r,  where N := ν∂_rω^f + F_r.

The implemented row is rs_k[ω_ξ − q2_k ω − tsin_k D_θω − Rm_k ω], i.e. rs_k[ω_ξ − RΛ_k^{impl} ω]. On the true solution it therefore evaluates to

  rs_k·[ (R/ν)N − (R/ν)F_r + R(Λ_k − Λ_k^{impl})ω ].   (A1)

The three terms are:
1. (R/ν)N is the Theorem-M term.
2. −(R/ν)F_r is the missed flux. Tested against e^{−imφ} it gives exactly mid_bmirrow's C_{k,m}.
3. R(Λ_k − Λ_k^{impl}) is the symbol (DtN-model) defect, which lives in the η_k leaves.

So C_{k,m} is not a new physical effect. It is the bookkeeping gap between the strong Robin row and the conormal functional that Theorem M bounds. The gap exists because the Robin row prescribes ∂_rω, while the conormal row prescribes ν∂_rω + F_r.

### A.2 (i) Rigorous bound on C_{k,m} in norms X controls [PROVED; numbers (F)]

The "trace constant of q" that mid_bmirrow Lemma F left OPEN is not needed. X is a weighted SUP norm on the closed exterior, including r = R, so traces are controlled pointwise.

With the R-b weights (k ≠ 0: d = Σ sup Ŵ³V|ω_j|, a₁ = Σ sup Ŵ²V|∇ψ_j|, Ŵ(R,·) ≥ (1+R)^{1/2}, V = (1+R)^{1/4}), for every j ≠ 0 and k − j ≠ 0:

  sup_Γ |ũ_{r,j} ω_{k−j}| ≤ (1+R)^{-3}·(Ŵ²V|∇ψ_j|)(Ŵ³V|ω_{k−j}|).

Cauchy–Schwarz with ∮ Th^{-1}dφ = 2πη^{-1/2} then gives

  |C_{k,m}| ≤ (R/ν)·sup_θ|rs_k|·η^{-1/4}·(1+R)^{-3}·Σ_j(a-part)(d-part).   (A2)

This is a bilinear monomial of the (a, d) type in the Wiener sum, so it is already of the form that the Lip bound handles. Values of the prefactor (R/ν)·sup|rs_k|·η^{-1/4}·(1+R)^{-3}, over the Ω window (F):

| k | sup\|rs_k\| | prefactor | per unit trace (no weight factor) |
|---|---|---|---|
| 1 | 2.21e-2 | 1.18e-4 | 1.22e2 |
| 2 | 1.11e-2 | 5.9e-5 | 60.9 |
| 5 | 4.45e-3 | 2.4e-5 | 24.5 |
| 10 | 2.27e-3 | 1.2e-5 | 12.5 |
| 30 | 8.54e-4 | 4.6e-6 | 4.7 |

- **Monomials with a k = 0 factor.** These use e (weight Ŵ) and a₀ (weight 1), so the gain is only (1+R)^{-1/2} or (1+R)^{-5/4}: multiply the per-unit-trace column by that factor.
- **The k = 0 ω row.** Here rs₀ ≈ 1 and the per-unit-trace prefactor is 5.5e3. It belongs to the velocity-form k = 0 route (07), not to these rows.

Status: bound PROVED, and the trace-constant gap is CLOSED. It adds a Lip monomial of size ≤ 1.2e-4 (k≠0 × k≠0). The (1+R)^{-1/2} k=0 cross-terms need to be re-summed in the ASM_YNORM max formula: TO DO, x̄-free.

### A.3 Aliasing, checked against spec_core [CONFIRMED, and WORSE than stated]

**Mechanism.**
- D_θ = Th^{-1}∂_φ, and rs_k(θ(φ)), q2_k(θ(φ)) are analytic in φ only in the strip |Im φ| < arccosh(1/a_L) = 0.3641.
- Their φ-Fourier coefficients therefore decay like ρ^{|m|}, with ρ = (1 − √η)/a_L = 0.6948.
- A degree-M trigonometric polynomial is mapped to a non-polynomial. Collocation on Np nodes aliases at size ~ρ^{(Np−1)/2 − M} × scale.

**Concrete test (iface_nomega.py partA).** Random real trig polynomials of degree M, compared against the exact D_θ² = f″/Th² − a sin φ f′/Th³ and against the true φ-Fourier coefficients of the k = 1 row function (fine grid, 4096 points).

| Np | M | D2thL rel. error | row-coefficient alias (rel.) | true row tail Σ_{\|m\|>(Np−1)/2} |
|---|---|---|---|---|
| 49 | 2 | 1.6e-3 | 3.6e-6 | 2.7e-5 |
| 49 | 12 | 1.6e-2 | 5.6e-4 | 5.6e-3 |
| 49 | 24 | 0.33 | 5.3e-2 | 0.39 |
| 97 | 2 | 5.3e-7 | 2.4e-9 | 1.7e-8 |
| 97 | 12 | 4.1e-6 | 3.4e-7 | 3.5e-6 |
| 97 | 48 | 0.46 | 4.1e-2 | 0.61 |

The rates match ρ^{(Np−1)/2−M}: for example ρ²² = 3.3e-4 at Np = 49, M = 2. The collocated ring operator D2thL = DthL·DthL (used by ring_m's sqrtm) is itself aliased. So the implemented ring rows are an aliased discretisation of the continuum row, and not only in the projection step.

**Consequences.**
- N2: the continuum ring residual of x̄ is ≈ Σ_n |ω̂_n| ρ^{(Np−1)/2−|n|}.
- Z0: A is built from the aliased DF, so the top modes carry O(0.1–0.5) defects.
- Neither can reach the 1e-10 level unless Np ≳ 2(M_eff + 63) + 1, since ln(1e-10)/ln ρ = 63.

### A.4 (ii) Proposed reformulation (recommended) and the code change it implies

**R1. Galerkin (Fourier-projected) ring rows in φ, with over-integration.** Replace the nodal ring rows by

  Row^ω_{k,m} = (1/2π)∮ rs̄_k(θ(φ))·[ω_ξ − q2_k ω − tsin_k D_θω − 𝓡_k ω − (1/ν)(D_θψ̃·ω)_k] e^{−imφ} dφ,  |m| ≤ (Np−1)/2,

and similarly for the ψ row. The details:
- The integrand is evaluated on a fine uniform φ-grid of Nq ≥ Np + 130 points (so quadrature error ≤ ρ^{Nq−Np} < 1e-20 relative), using exact analytic forms of 1/Th, D_θ and D_θ² on trig polynomials (A.3 formula), not DthL·DthL.
- 𝓡_k = j2(z − √(z² − D_θ²)) is applied on the fine grid, i.e. sqrtm of the fine-grid exact D_θ², or better its θ-Fourier form below.
- rs̄_k := rs_k(Ω̄) is FROZEN at a fixed Ω̄ (see B.3). Row scaling is a free choice, so the zero set is unchanged.
- The added −(1/ν)(D_θψ̃ ω)_k term removes C_{k,m} exactly (A.1). It is quadratic, so F stays polynomial in (ψ, ω). Its sign and splitting must be matched to Theorem M's F; it must be the same F.

**Effect.**
- The finite block of DF equals P_M DF P_M exactly. Z0 only sees the analytic tail blocks P_{>M}DF P_{≤M}, bounded by Σ_{|m|>M} |ĉ_{m−n}| ≤ sup_{strip s}|c|·e^{−s(M−|n|)}/(1−e^{−s}) for any s < 0.364.
- By mid_bmirrow Prop. R, the rows are exactly −Φ(g_{k,m})/(2πν) (plus the symbol defect), with g_{k,m} = rs̄_k e^{−imφ}/Th. There is no aliasing remainder and no C term.
- The finite residual of x̄ (N2) is Galerkin-orthogonal on |m| ≤ M. The continuum tail P_{>M}(row) of x̄ is an explicit function that is evaluated rigorously, and it must be ≤ the target. This forces the ring trace of x̄ to be resolved with ρ-margin, which is a real resolution requirement, not a formality.

**R2 (the alternative, cleaner but costly): exact multipliers.** Make φ = θ at the ring. That means a(L) = 0, which requires redefining DCHEB near ξ = L, and DCHEB is "fixed forever". Then q2 and tsin are trig polynomials of degree 2 and 1 in θ, and 𝓡_k and Λ are exact θ-Fourier multipliers. Drop rs (use a per-k constant). The row maps degree M to degree M+2 exactly, so there is no tail. The cost: the wake at r = 100 (angular width ~√(ν/R) ≈ 0.018) needs Np ≈ 10³ without the stretch. NOT recommended at present.

**"Exact per-mode DtN" in θ is NOT viable.** The Oseen DtN is diagonal only for e^{−λr cos θ}ω, and at R = 100 that conjugation factor is e^{±λR} = e^{±1625}. The asymptotic symbol with the resummed m-part (spec_core) is the right structure. Its model error is the η_k leaf (A1), not an aliasing problem.

**Code change implied (spec_core.resid, ring block, plus precond).**
1. Replace the per-node rows F[:, −1, :] and G[:, −1, :] with the fine-grid Galerkin projection: interpolate the ring traces (ω, ω_ξ, ψ, ψ_ξ, per time harmonic) to Nq points by zero-padding FFT; evaluate the row there; take FFT/Nq and keep the Np coefficients; write them into the Np ring slots as coefficients. The unknowns stay nodal, and only the row space changes.
2. Build D_θ and D_θ² on the fine grid from exact 1/Th, and use sqrtm there. At Nq ≈ 200 this is cheap and memoised per (k, Ω) as now.
3. Freeze rs at Ω̄ (a new attribute `RS_OM`).
4. Add the convective trace term: `(psL_fine_th − R cos th)·omL_fine/nu`, per time node, dealiased in t. It is the same product that `flux` already forms for the ψ wake closure, before the ∮.
5. Mirror the changes in precond. The precond is only a preconditioner, so the FD version can stay approximate.

Status: R1 PROPOSED (math complete, code not written). The bound on the analytic-tail Z0 block is standard (Cauchy estimate on the strip), but it still needs to be written out with sup_{strip}|rs q2| etc. evaluated rigorously: x̄-free, TO DO.

---

## (B) N4-Ω

### B.1 The Ω-dependence makes F non-polynomial [PROVED]

In spec_core the ring rows are:
- ω row: rs_k(Ω)[ω_ξ − q2_k(Ω)ω − tsin_k(Ω)D_θω − 𝓡_k(Ω)ω];
- ψ row: ψ_ξ + Λψ − C_k(Ω)ω − flux_k/(2πikΩ).

The ω-row coefficients depend on Ω through μ = λ√(1 + iε), with ε = 4νkΩ and λ = 1/(2ν), z = μR, t = λ/μ. They are analytic and not polynomial, so the monomials G_k(Ω)·ω_k are transcendental in Ω. In the ψ row, C_k(Ω) is a Laplace transform in kΩ, and the flux term is (quadratic)/Ω, i.e. cubic-rational.

So ASM §8.1 ("F exactly quadratic, Z₂ constant, r* = ∞") and §10.3 (Lip ≤ 1) are FALSE for F with DtN rows. D²F contains the terms ∂_ΩG_k[h_Ω, h_ω] and ∂²_ΩG_k ω_k[h_Ω, h_Ω], and higher derivatives are nonzero. Z₂ must be taken over a ball, with r* ≤ the distance from Ω̄ to the edge of the window where the bounds hold. This confirms the referee's N4-Ω flag.

Closed forms: dz/dΩ = ikR(1+iε)^{−1/2}, d²z/dΩ² = 2νk²R(1+iε)^{−3/2}, |d³z/dΩ³| = 12ν²k³R/(1+ε²)^{5/4}. Moreover q2 ≈ λR cos θ − z + O(1), so ∂_Ωq2 ≈ −∂_Ωz. Values over the window:

| k | ε | \|dz/dΩ\| | \|d²z/dΩ²\| | \|d³z\| |
|---|---|---|---|---|
| 1 | 0.06 | 99.9 | 6.1 | 1.1 |
| 5 | 0.3 | 491 | 146 | 129 |
| 10 | 0.6 | 935 | 503 | 811 |
| 20 | 1.1–1.3 | 1.64e3 | 1.34e3 | 3.3e3 |
| 30 | 1.7–1.9 | 2.15e3 | 2.04e3 | 5.8e3 |

### B.2 Per-harmonic derivative sizes of the ring operators, k ≤ 30, Ω ∈ [0.4524, 0.5215], Np = 49 (F)

Notation: sup over θ and over 9 Ω values; ‖·‖ is the ∞-operator norm of the Np×Np matrix. rs is frozen at the evaluation Ω.

| k | sup\|∂q2\| | sup\|∂²q2\| | sup\|rs ∂q2\| | sup\|rs ∂²q2\| | sup\|rs ∂tsin\| | ‖rs ∂𝓡‖ | ‖rs ∂²𝓡‖ | sup\|∂ log rs\| | ‖∂C_k‖ | ‖∂²C_k‖ | ‖C_k‖ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 150 | 15.3 | 2.21 | 0.157 | 5.9e-4 | 0.051 | 0.0093 | 2.21 | 840 | 1.19e4 | 284 |
| 2 | 298 | 60.5 | 2.21 | 0.330 | 6.5e-4 | 0.051 | 0.019 | 2.21 | 394 | 4.9e3 | 127 |
| 3 | 443 | 134 | 2.20 | 0.507 | 6.8e-4 | 0.051 | 0.027 | 2.20 | 247 | 3.3e3 | 77 |
| 5 | 721 | 352 | 2.18 | 0.839 | 7.0e-4 | 0.049 | 0.043 | 2.18 | 137 | 2.9e3 | 39 |
| 10 | 1.31e3 | 1.12e3 | 2.12 | 1.47 | 6.6e-4 | 0.043 | 0.069 | 2.12 | 55 | 2.1e3 | 13.7 |
| 15 | 1.73e3 | 1.88e3 | 2.04 | 1.77 | 5.8e-4 | 0.037 | 0.078 | 2.04 | 30 | 1.75e3 | 6.7 |
| 20 | 2.04e3 | 2.46e3 | 1.96 | 1.87 | 5.0e-4 | 0.031 | 0.076 | 1.96 | 18 | 1.66e3 | 3.8 |
| 30 | 2.48e3 | 3.15e3 | 1.84 | 1.84 | 3.8e-4 | 0.022 | 0.063 | 1.84 | 8.1 | 1.38e3 | 1.6 |

The full table for k ∈ {1,…,6, 8, 10, 12, 15, 20, 25, 30} is in the script output. wake_Cm is converged in its truncation T: T = 1e3, 4e3 and 1.6e4 agree to 3 digits in ‖C‖ and ‖∂C‖, and to 15% in ‖∂²C‖ at k = 1.

**Reading the table.**
- In the rs-normalised ω row the Ω-sensitivity is O(1) and uniform in k: g₁ := sup|rs(∂q2 + ∂tsin D_θ + ∂𝓡)| ≤ 2.27 and g₂ ≤ 1.95. The raw row sensitivity (~150k) is almost exactly cancelled by rs ~ 1/|1 − q2|.
- rs itself moves at relative rate 2.2, so a row scaled by rs(Ω) picks up an extra 2.2·|ω_ξ-part| in the Ω-derivative. Freezing rs at Ω̄ removes this.
- The ψ wake closure is the dominant Ω-nonlinearity: ‖∂C‖ ≈ 840 and ‖∂²C‖ ≈ 1.2e4 at k = 1, and ‖∂²C‖ does not decay with k (≈ 1.4e3 at k = 30).
- The flux/(2πikΩ) term adds relative factors 1/Ω ≤ 2.21 and 2/Ω² ≤ 9.8.
- The symbol-level numbers are ~1e4× smaller than the MP-rigorous bound Ĉ′ = 1.39e4|k| of ASM_DTNL1. Converted to the rs-normalised ξ-row: rs·R·Ĉ′k ≈ 0.022·100·1.39e4 ≈ 3e4 at k = 1, against the symbol value 2.2. That is exactly the Kato/MP slack already flagged there. Note that ASM_DTNL1/M1/REWT/OMCOL were done at ν = 0.04 and Ω ∈ [0.35, 0.40]; Re = 65 needs the RERUN-65 patch with Ω ∈ [0.45, 0.52].

### B.3 Architecture

**No change of variables makes the DtN-row F exactly quadratic** [PROVED in the following sense]. The ring operator encodes the exterior resolvent (ikΩ + L_ext)^{−1}. That is a non-rational function of Ω (it has branch points at μ = 0, i.e. at ikΩ = −λ/2), and it stays so under any change of variables:
- Time rescaling already makes the interior linear in Ω.
- A space rescaling x → x/Ω moves Ω into the viscosity and into the cylinder radius.
- Multiplying unknowns by Ω-dependent harmonic factors multiplies G_k(Ω) by a scalar, and it stays transcendental.

The only exact cure is to not eliminate the exterior. There are two options.

**Option E (RECOMMENDED): F posed on the whole exterior (T2-readG).**
- F is the whole-domain vorticity/stream system, with Ω entering only as Ω∂_τ. Then F is exactly quadratic, §8.1 and §10.3 hold as written, and N4-Ω DISSOLVES.
- The DtN rows move out of F and into A: A = (interior solve closed by Λ_k(Ω̄)) ⊕ exterior inverse, all at fixed Ω̄.
- Their Ω-dependence then enters only Z0 = ‖I − A DF(x̄)‖, where DF(x̄) is at Ω̄. So there is no Ω-derivative at all, only the η_k defects (D_true − D_model at Ω̄), which the ledger already carries (DtN-k0, DtN-k≠0, DtN-odd, ANNULUS).
- IFACE-ROWS also becomes a Z0/η question. Prop. R plus (A1) give exactly the D_true − D_impl defect, and aliasing only affects how A is built. That is harmless once Z0 is computed with Galerkin rows (R1) or bounded rigorously.
- Price: N2 needs a rigorous exterior residual of x̄ (x̄ must be defined on r > 100: interior spectral field ⊕ computed exterior e_m, as in A1(b)). T2-readG must be confirmed.

**Option K (keep the DtN rows in F): explicit extra Z₂ over the ball [PROVED form, (F) numbers].** Let r_Ω ≤ r* := min(Ω̄ − 0.4524, 0.5215 − Ω̄) (≈ 0.03). Freeze rs at Ω̄. Multiply the ψ ring row by Ω/Ω̄: this is a legitimate row scaling since Ω ≥ 0.45 on the ball, and it makes the flux term flux_k/(2πik Ω̄), which is quadratic. For ‖x − x̄‖ ≤ r ≤ r*,

  ‖A(DF(x) − DF(x̄))‖ ≤ r·[ Z₂^{quad} + Σ_k β_k(2g₁,k + g₂,k t̄_k + r g₂,k) + Σ_k β^ψ_k(2c₁,k + c₂,k t̄_k + r c₂,k) ],

where:
- t̄_k = the ring sup of ω̄_k (a trace fact; ASM_OMCOL's t_k);
- β_k, β^ψ_k = ‖A‖ restricted to ring row k (ASM_REWT's β);
- g₁ ≤ 2.27, g₂ ≤ 1.95 for all k ≤ 30;
- c₁,k = ‖Ω̄^{-1}∂_Ω(ΩC_k)‖ ≲ ‖∂C_k‖ + ‖C_k‖/Ω̄, i.e. 1.4e3 (k=1), 0.44e3 (k=3), 1.6e2 (k=5), 11 (k=30);
- c₂,k ≲ ‖∂²C_k‖ + 2‖∂C_k‖/Ω̄ ≈ 1.5e4 (k=1), 1.4e3 (k=30).

The radii polynomial becomes Z₂(r*)r² − (1 − Z₀)r + Y₀ with r ≤ r*, which is fine because r ~ 1e-9 ≪ r* = 0.03.

**Size check.** The ω-row part adds ≈ β(4.5 + 2t̄), so it is negligible next to ‖A‖. The ψ-row part adds ≈ β^ψ_1(2.8e3 + 1.5e4 t̄₁), which is comparable to the ASM_REWT βL term. It closes by the same Theorem-R arithmetic if β^ψ ≲ 1. These numbers are symbol/model-level. A rigorous version needs the D_true Ω-derivatives, i.e. the ASM_DTNL1/DTNM1 MP bounds, which are ~1e4× larger. That is where Option K becomes expensive.

**Verdict:** adopt Option E. Option K is the fallback, and it is closed in form. Its rigorous constants are only as good as the MP bounds (1.39e4|k|, m₁ ~ 1e4–1e5).

---

## Status

| item | status |
|---|---|
| A.1 exact relation: implemented row = rs[(R/ν)N − (R/ν)F_r + R(Λ−Λ^impl)ω] | PROVED (given local H², as in mid_bmirrow) |
| A.2 bound on C_{k,m} via X sup-traces, prefactor ≤ 1.2e-4 (k≠0 pairs) | PROVED; numbers (F); k=0 cross-terms to re-sum |
| mid_bmirrow Lemma F "trace constant OPEN" | CLOSED (X is sup-weighted up to r=R) |
| mid_bmirrow constants used δ_R=0.025 and ν=0.04 | ERRATUM: a_L = 0.93718, η^{-1/4} = 1.693 |
| A.3 aliasing ~ρ^{(Np−1)/2−M}, ρ = 0.6948; D2thL itself aliased | CONFIRMED (F), worse than stated |
| A.4 R1 Galerkin rows + convective trace term + frozen rs; code change specified | PROPOSED; analytic-tail Z0 bound TO WRITE |
| B.1 F not polynomial in Ω with DtN rows; §8.1/§10.3 fail for that F | PROVED |
| B.2 per-k derivative table k ≤ 30 | COMPUTED (F), INDICATIVE |
| B.3 no change of variables restores quadraticity with DtN rows in F | PROVED (non-rational resolvent) |
| B.3 Option E (F on whole exterior): N4-Ω dissolves into Z0/η | RECOMMENDED; depends on T2-readG and an exterior N2 |
| B.3 Option K extra-Z₂ formula | PROVED form; constants (F) or MP-rigorous (~1e4× larger) |

## Self-referee

1. **The sign and splitting of the added trace term (A.4) are asserted, not checked against Theorem M's text.** I did not read Theorem M itself. The rule is "same F as Theorem M". If mid_bmirrow's F (j≠0, q only) is the one used, then the x̄×x̄ part of ũω must sit in Y₀ and not in the row. OPEN.
2. **A.2 assumes the R-b weights hold on r = R from the exterior side**, i.e. X is posed on the whole domain. If X ends at r = 100 with separate exterior norms, that exterior norm's trace constant is needed instead.
3. **All B.2 numbers are float finite differences** (h = 1e-4 for the symbol and 1e-3 for C_k), at Np = 49 on a 9-point Ω grid. They are sups over the grid, not over the interval. C_k's ‖∂²‖ carries ~15% FD/T error at k = 1. INDICATIVE only.
4. **𝓡 derivatives were taken on the aliased D2thL (Np = 49).** Per A.3 the operator itself is 1.6e-3–0.3 off, so its derivatives inherit that. The O(1e-2) sizes are robust; the digits are not.
5. **g₁ and g₂ are symbol-level.** The rigorous DtN is D_true (A1) plus the MP bounds, so Option K's rigorous constants are 1e4× larger (B.2, last bullet). I did not re-derive ASM_DTNL1 at ν = 2/65. Its Ĉ′ grows with μ = (1+δ)/ν, roughly ×1.3: RERUN-65.
6. **The "no change of variables" claim is argued by non-rationality in Ω of the exterior resolvent.** It rules out polynomial F with an eliminated exterior. It does not rule out adding the exterior as unknowns, which is exactly Option E.
7. **Option E shifts the cost to N2 on the exterior and to T2-readG.** I did not verify that group A / 07 give an exterior-residual evaluation route for a computed x̄ extension.
8. **The aliasing test used random O(1) coefficients**, which is worst case. For a resolved x̄ the effective alias is Σ|ω̂_n|ρ^{M−|n|}, which is smaller. The requirement (Np−1)/2 ≳ M_eff + 63 is stated in terms of M_eff and is not proved for x̄.
9. **The ρ-rate claim for the rs·q2 coefficients assumes that rs has no pole in the strip |Im φ| < 0.364.** q2 = 1 there was not checked. If it occurs, use a smaller strip s.
10. **The wake_Cm Ω-derivative was not interpreted physically.** The large ‖∂²C‖ (k-flat) may come from the strip regularisation e2 of the line source rather than from physics. If so, R1/Option E sidesteps it anyway.
