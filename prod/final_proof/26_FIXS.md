# 26 — Fix(S) obligations (List I #8)

S(x₁,x₂,t) = (x₁,−x₂,t+T/2). Scripts: `scripts/symmetrise.py` (projection + `--test`). Sandbox runs < 10 s each.

## 1. Action of S on the stored unknowns [PROVED, by reading spec_core / spec_newton]
- Grid: φ_j = 2πj/Np, Np odd, so φ_j ↦ −φ_j is the index map j ↦ (−j) mod Np (exact). θ = φ − a(ξ) sin φ is odd in φ, Th = 1 − a cos φ even, c = a₁ sin φ/Th odd; so φ ↦ −φ is exactly θ ↦ −θ, i.e. y ↦ −y, at every ξ.
- Time: τ ↦ τ + π is harmonic k ↦ (−1)^k (spectral; NT = 2K+1 odd, so not a node shift).
- Fields: ψ, ω odd under reflection (u₁ = ψ_y even). (Sψ)(τ,ξ,φ) = −ψ(τ+π,ξ,−φ), same for ω. Scalars D, Ω, Re fixed.
- This is exactly `spec_newton.S_apply`; S² = I to 1e-16 (measured).
- Residual rows transform like the fields (G, F rows odd); the three scalar rows are invariant.

## 2. Equivariance of F = spec_core.resid ('fixRe', wake on, RING_S = WAKE_S = 1) — MEASURED, N=24, K=3
Random state (decaying in ξ), `python3 scripts/symmetrise.py --test 24 3`:

| quantity | error |
|---|---|
| ‖resid(Sx) − S resid(x)‖/‖resid(x)‖, fixRe and eps | **4.8e-8** |
| same, WAKE off | ~1e-14 (block max 6e-11 abs on scale 2e2) |
| same, WAKE on, state band-limited to \|k\| ≤ K/2 | **1.3e-14** |
| J(x_s)Sv vs SJ(x_s)v, FD h=1e-6 | 1.3e-6 (FD truncation level) |
| phase row invariance | 2.8e-17 |

Block localisation: interior G, F rows 4e-12 abs; F ring row 7e-14; scalar rows 2e-15; **G ring row 2.7e-4 abs** (wake on only). `wake_Cm(k,Ω)` commutes with the φ-reversal to 1e-14 (k=1,2,3), so the defect is not in C_k.

**Diagnosis [PROVED by the band-limited test + reading the code]:** the wake flux `(psL @ DthL.T)*omL` is a pointwise product on the NT time nodes with **no time dealiasing**. Harmonics |k| > K alias, and the spectral half-period shift does not commute with aliasing when NT is odd. Everything else in resid is equivariant to round-off.
- Continuum F (the certificate's operator): equivariant exactly — under reflection Dθψ is even and ω is odd, so Dθψ·ω is odd, like the flux row's other terms; the ring weight w_q is even, the time shift commutes with products. [PROVED]
- Discrete fix (not applied; I may not edit spec_core): compute `flux` with the padded product, `S.prod` restricted to the ring, i.e. `_trunc(_pad(dthψ)·_pad(ω))` over τ. Then discrete resid is equivariant to round-off. At a converged smooth orbit the aliased part is of size of the |k| > K/2 tail, so it is small but not zero. Until fixed, the pod's Newton iterates carry an O(alias) anti-symmetric residual that `S_proj` in the preconditioner hides.

## 3. The phase functional [PROVED]
newton_ff2: ph ∝ w₁ symmetrised over φ ↦ −φ, w₁ = k=1 harmonic of ω. Under S the k=1 harmonic of ω becomes (−1)·(−1)·ω₁(−φ) = ω₁(−φ). Since ph is even in φ and the φ-reversal is a permutation, ⟨ph, (Sω)₁⟩ = ⟨ph, ω₁⟩. **S-invariant for every x, whether or not ph was built from an S-symmetric state.** No fix needed. The drag row uses wgt = sin θ₀·Th₀ (odd) against ω_ξ − ω (odd), time mean over τ: invariant [PROVED; measured 2e-15].

## 4. A and T
- A can be taken S-equivariant: replace any A by A_S = ½(A + S A S) (S is an isometry of X and Y since all weights, W(x), and grid quadratures are even in y and time-shift invariant — W depends on r and x₁ only). If ‖I − A DF(x̄)‖ ≤ Z for S-invariant x̄ and equivariant DF(x̄), then ‖I − A_S DF(x̄)‖ ≤ Z (average of two conjugates of the same bound). ‖A_S‖ ≤ ‖A‖. So no bound in the NK chain worsens. [PROVED, given X, Y norms S-invariant — **check** that the certificate's weights/cutoffs (Φ conjugation, if CONJ is ever on: Φ is cosine-in-φ, hence even — OK) have no y-odd pieces.]
- In the code: preconditioner is wrapped as S_proj∘pc.solve (`fix=True`), which is A restricted to Fix(S) — fine for the solve on Fix(S).
- T = I − A_S F: for x ∈ Fix(S), F(Sx) = SF(x) gives F(x) ∈ Fix_Y(S), A_S maps Fix_Y → Fix_X, so T(Fix S) ⊂ Fix(S) [PROVED for continuum F; for discrete F only after the §2 flux fix, or by using the certificate's indep_modes parametrisation].
- Fix(S) is a closed linear subspace, so the NK ball intersected with Fix(S) is complete; Banach fixed point applies there.

## 5. Changes to 00_THEOREM (do not edit here; record for the author)
- Existence: unchanged, and the solution is in Fix(S) (item 2 already).
- **Uniqueness: only "x* is the unique zero of F in B(x̄, r) ∩ Fix(S)".** Zeros in B(x̄, r) that are not S-symmetric (e.g. symmetry-broken branches, which do not exist at Re=65 as far as known but are not excluded) are not covered. Time translates of x* stay in Fix(S), and the phase row removes them, as before. Pure reflection (S composed with a π shift) maps Fix(S) to itself, so it adds no new zeros inside Fix(S). This is argued, not checked numerically.
- Structural lemma list: "Fix(S) invariance" now requires F equivariance (continuum: PROVED §2) and A replaced by A_S (§4).

## 6. Pod usage
`cd /workspace/orbit65v5 && python3 -u symmetrise.py orbit65v5_FF2_N72_K8.npy 72 8 65` (copy scripts/symmetrise.py there first; it finds spec_core in cwd). Reports ‖x − Sx‖/‖x‖, |R| before/after, saves `*_FIXS.npy`. Not run here (no orbit file in sandbox).
