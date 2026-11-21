# 457 — remaining items, round 1 (updates 456)

## A. Item 1 (the structural gap): Schwarz is not needed  [P] algebra, [C] constants

**A1. Global state split with Dirichlet modes of D.** Let D = {1 < r < b}, V_D = div-free H¹₀(D) fields extended by 0
(they lie in the global space: div-free, zero on the wall, compact support). Let B_D = ν A_S − s(r) on V_D
(A_S = Dirichlet Stokes operator of D, s = radial majorant of the strain, §C), self-adjoint; Π = its spectral projector
onto eigenvalues < δ; Q = I − Π on the GLOBAL div-free space (L²-orthogonal complement of ran Π).
For any global disturbance v (div-free, v = 0 on the wall):
   ½ d/dt |Qv|² = ⟨∂_t v, Qv⟩       (⟨∂_t Πv, Qv⟩ = 0: Πv ∈ ran Π ⊥ Qv)
                = −ν⟨∇v, ∇Qv⟩ − ⟨U·∇v + v·∇U, Qv⟩     (pressure drops: Qv div-free, zero on the wall, decaying)
and ⟨∇e_j, ∇f⟩ = λ_j⟨e_j, f⟩ + ∮_{r=b} (σ(e_j)n)·f for an eigenfunction e_j and global f (Green on D; σ = Cauchy stress
of (e_j, p_j)): for f = Qv the first term vanishes, so the Π→Q viscous coupling is a BOUNDARY TRACTION pairing at r = b,
bounded by |σ(e_j)n|_{L²(r=b)} |Qv|_{L²(r=b)} ≤ C_j |Qv|^{1/2}|Qv|_{H¹}^{1/2} (trace inequality).  No interface data,
no time derivative of data, no Schwarz iteration.  Advection U·∇Qv is skew on the global space (div U = 0, Qv = 0 on the
wall, decay) — no U term.  So Q's own energy obeys
   ½ d/dt |Qv|² ≤ −⟨B v, Qv⟩_global-parts + (Π→Q couplings, finite rank in the coefficients of Πv)
with the comparison holding where Q lives in D (B_D-gap δ) — but NOT in the far field (no diffusion gap there).

**A2. Far field: velocity-energy (inner) / weighted-vorticity-energy (outer) glue at a WIDE annulus [b, b + L].**
Cutoff χ: 1 on r ≤ b, 0 on r ≥ b + L, |χ′| ≤ 1/L. The only dangerous term is J_pres = 2∫χχ′ p v_r on the annulus.
Its wall part p_w has modes c_m r^{−|m|}, |c_m| = ν|ω_m(1)| (456 §2.3): on r ≥ b it carries the factor b^{−|m|}.
**Correction to 455:** the wall-trace term IS bounded, by time integration WITHOUT a Volterra loop:
   ∫₀ᵀ |ω_m(1,t)| dt ≤ ∫₀ᵀ |∂_n Φ_S(t)v₀| + ∫₀ᵀ∫₀ᵗ |∂_n Φ_S(t−s)F(s)| ds dt,   F = −P(U·∇v + v·∇U),
   |∂_n Φ_S(t) f|_{L²(∂)} ≤ C_tr t^{−3/4} |f| (analytic Stokes semigroup, D(A^{3/4}) ⊂ H^{3/2}),
   |F(s)| ≤ U_∞|∇v(s)| + G|v(s)|,   and ∫₀ᵀ |∇v|² is bounded by the ENERGY estimate (Π part computed, Q part decaying) —
   the trace quantity never feeds back into its own bound.  (455 closed the loop through the trace itself; that is what
   produced the Mittag-Leffler blow-up.)
   => ∫₀ᵀ |J_w| dt ≤ 2 L⁻¹ ν b⁻¹ √(2π ln((b+L)/b)) C_tr (4 T^{1/4} |v₀| + C T^{3/4} (U_∞ C_E^{1/2}/√ν + G T^{1/2}) |v₀|).
   With b = 7, L = 10, ν = 0.04, T = 16.4, U_∞ = 1.19: prefactor 2·0.1·0.04/7 ≈ 1.1e-3 times O(10–50) C_tr C_E^{1/2}
   — small, an ADDITIVE term in the Q-block contraction.  [C] on C_tr (Stokes trace-smoothing constant on the disc
   exterior) and C_E (period energy constant from the computed Π-evolution).
   The interior pressure part (Lap p = −2∂_j(v_i∂_iU_j)) is bounded by 2|v·∇U| on the annulus (453) — local, small for
   large b (|∇U| ≤ 0.54 beyond r = 6).  The vorticity-side cutoff terms are commutators with w = curl v on the annulus,
   controlled by the dissipation |∇v| there.
=> H4 (Schwarz) is REPLACED by: A1 (exact algebra) + A2 (one trace-smoothing constant + energy constant).

## B. Item 3: eigenvalue counts on D  [N] (collocation, converged in resolution; rigorous enclosure still to do)
stokes_annulus.py: Dirichlet Stokes on 1 < r < 7, # eigenvalues < 83 (= (s̄ + δ)/ν with global s̄ = 3.26):
   914 (N = 60 and 90 agree; Weyl 996).
stokes_pot.py: # eigenvalues of ν A_S − s_rad(r) below δ = 0.05, s_rad = time/angle sup of the strain (radial majorant):
   121 (N 60), 118 (N 90); with a 20% safety margin on s: 145.
=> the near-field slow block drops from ~1.0·10³ (456) to ~1.2·10² by using the strain as a POTENTIAL in the comparison
   operator instead of its global sup.  (Valid: S(t,x) ≥ −λ_max I pointwise for trace-free symmetric 2×2, λ_max ≤ s_rad(r).)

## C. Item 4: radial strain majorant (sampled, 16 phases, 256 angles)
s_rad(r): 3.26 (r = 1.001), 2.74 (1.03), 1.31 (1.17), 0.69 (1.74), 0.49 (2.47), 0.42 (3.21), 0.38 (3.95), 0.36 (4.69),
0.34 (5.43), 0.32 (6.17), 0.31 (6.91).  Rigorous version: interval evaluation of grad U from the spectral orbit + lift.

## D. Updated certificate size
  near field (B_D with strain potential): ~1.2·10² (1.45·10² with margin)
  mid-field low wake modes: ~2.7·10²;  multipoles: ~40;  phase: 1
  TOTAL ≈ 4.3·10² – 4.6·10² validated one-period linear integrations (down from ~1.3·10³ in 456).

## E. Still open after this round
1. C_tr (Stokes trace smoothing on the disc exterior, explicit) and C_E (from the computed Π block) — A2's constants.
2. Mid-field high/low split HQ (Lemma 2.2 of 456) and its count (~270, Weyl only).
3. Rigorous enclosures: eigenvalue count of B_D (interval collocation or Lehmann bounds); orbit sups by interval.
4. Validated one-period integrator (code).
5. Far-wake Theorem A (ledger) and phase-mode sanity.
