# 184 — Attack on the three Tier-1 items: residual gap, k=0 exterior, item 29 (σ₃/ζ₃ measured directly)

Scripts: scripts/loop.py (Π_c = ‖XY‖), scripts/loop2.py (full E on the pair space: ‖E‖, ‖E²‖, ζ₃ = ‖E³‖, σ₃ = ‖I−E+E²‖, θ-weighted,
pieces restricted to their Ŷ classes Π₁y ∈ D(H¹₀(r≤ρ_b)), Π₂y ∈ D(H¹₀(r≥ρ_a)); env BORD=phase, FILT=M), scripts/ydefect.py.
Layout 105/154 production (ρ₀,ρ₀′,ρ_a,ρ_b,S₁) = (20,24,28.9,34.7,[37,50]); stream partition; core = pol_k16 time-mean linearisation
(Dirichlet r=1, R_D=100), exterior = L_w. Ω = 0.4365431628. Lanczos values (lower bounds), FLOAT, IND.

## 1. Item 29 — σ₃ and ζ₃ measured directly (replaces 116's product majorants P₀ = xy)
| k | grid | θ | ‖E‖ | ‖E²‖ | **ζ₃ = ‖E³‖** | **σ₃** |
|---|---|---|---|---|---|---|
| 16 | N96 | 0.1 | 0.015 | 4.2e-6 | **1.6e-11** | **1.007** |
| 2 | N96 | 1 | 0.49 | 6.1e-4 | 2.3e-6 | 1.27 |
| 2 | N192 | 3 | 1.71 | 0.18 | **5.0e-3** | **2.17** |
| 1 (phase border) | N96 / N192 | 1 | 14.3 / 14.8 | 17.1 / 15.6 | **16.8 / 14.3** | 30 / 28 |
| 1 (no border) | N96 / N192 | 1 | 11 / 52 | 7.9 / 42 | 1.6 / 5.6 | 14 / 67 |
| 0 | N96 / N192 | 3 | 42 / 19 | 34 / 5.3 | **21 / 1.7** | 50 / 20 |
- **k ≥ 2: CLOSES with room.** σ₃ ≈ 1.0–2.2 (138 had 2.5–5.0; 116 feared 4–17), ζ₃ ≤ 5e-3. Even m = 1 (plain A) works at k ≥ 16 (‖E‖ = 0.015).
  The k = 2,3 wake eigenmodes that make x(2,3) ≈ 1–3 are NOT excited through the ring loop (Π_c(k=2,3) = 2e-4, 7e-5, stable N96→N384).
- **k = 0, 1: the gluing is not a contraction at this layout.** ‖E³‖ ≈ ‖E²‖ ≈ ‖E‖ ≫ 1, i.e. spectral radius ρ(E_k) ≳ 1: no odd order m helps
  (116's saturation argument presupposes Π_c < 1 AND small diagonal blocks). Diagnosis:
  - the core→exterior→core loop Π_c = ‖XY‖ is small (k=1 bordered 1.33/0.16/0.40 at N96/192/384; k=0 0.98/1.24/1.82, growing = I2);
  - what dominates is the **diagonal self-block created by the stream partition**: Π₁ of the core's own ring residual (the inward harmonic tail of ψ_E
    from S₁ into r ≤ ρ_b; Lemma 116-F's conserved moments). Filtering angular modes |m| ≤ M of that tail (= 116-B moment bordering) at k = 1:
    ζ₃ = 10.8 / 4.0 / 2.2 / 1.17 for M = 0/1/2/3 (N96) — decreasing but not < 1 by M = 3; at k = 0: 2.85 / 2.03 / 0.48 / 0.35.
- Consequence for 161: its m = 3 σ₃ inputs (61 at k = 1) are replaced by: k ≥ 2 σ₃ ≤ 2.2; **k = 0, 1 undefined until the low-k gluing is redesigned**.
  The joint T⊕Ê question is downstream of this and not addressed here.

## 2. Item I2 (k = 0 exterior) in the same frame
ζ₃(k=0) = 21 → 1.7 (N96 → N192, θ = 3), 1.5 at θ = 10; Π_c(0) = 0.98/1.24/1.82 growing with grid. Same verdict as 130: no contraction at k = 0
in the ring-glued design. With moment filtering M = 2–3, ζ₃(0) = 0.35–0.48 (N96, IND) — **the first sub-1 k = 0 number in this layout**, but
only at N96 and with filtered (bordered) low moments whose cost (rank ≈ 2M+1 exchange β_m, 116-B side costs) is not booked.

## 3. Item 1 (residual gap) — re-assessment
- **"TB-scale" is stale for stage-2 sizes:** the pod is Newton-polishing 16,14,270,8 at 30.6 GB (|R| 4.4e-8 at it 3, St/Cd identical to M = 160).
  The TB models (gal_pc) are for doc80 radial (1452 dofs/(k,m)) and M = 603/270 with p ≤ 64. The open question is whether 16,14 radial
  (≈ 227 dofs) meets the radial defect budget; 161 booked radial as fine only with doc80's p.
- **Y in AF form.** Thm 116-1's condition is on Y₀ = ‖F(x̄)‖ with Z₂ = L‖A‖²σ²; the equivalent X-space form uses Y_AF = ‖A₃F(x̄)‖ with
  Z₂ = L‖A‖σ. Computing Y_AF directly (one application of A₃ to F(x̄), as a GMRES solve with the existing PC for the in-space part plus
  gain × tail for the out-of-space part) removes the product ‖A‖·‖F‖ overestimate; it does not remove the need for a certified continuum tail.
- **Truncation defect measurement: NOT obtained.** ydefect.py (prolong + true residual at refined sizes) gives |R| = 3.7 (p 10→12) and 8.4
  (M 48→64) on pol_k16 — O(1), i.e. the packed Galerkin residual is not comparable across sizes (closure/trace rows and unnormalised test
  functions), not a truncation signal. Needs the basis-independent scaled residual (gal_dns's |R_j/‖Ay_j‖|) — OPEN.
- The residual budget cannot be re-evaluated until §1's k = 0,1 design exists (σ, ζ at k = 0,1 enter the core band).

## 4. Status
| item | status |
|---|---|
| 29: σ₃, ζ₃ for k ≥ 2 | **MEASURED (IND): σ₃ ≤ 2.2, ζ₃ ≤ 5e-3** — the ring gluing closes for all k ≥ 2 |
| 29: k = 0, 1 | **NEGATIVE (IND): ρ(E) ≳ 1 at this layout**; dominated by the stream-partition diagonal self-block; moment bordering M = 3 gives ζ₃ = 1.17 (k=1), 0.35 (k=0) at N96 |
| I2 (k = 0) | unchanged verdict; moment-bordered number 0.35–0.48 (N96 only) is the lead |
| 1 residual gap | reframed (stage-2 sizes feasible; radial defect + AF-form Y are the questions); truncation-defect measurement OPEN (ydefect.py not comparable) |
Next levers: (a) moment bordering with M ≥ 4 or a radial-mode (m=0,±1) exact exchange at k = 0, 1; (b) move the glue ring outward for k = 0, 1 only
(needs a mean flow beyond r = 100 to test); (c) basis-independent defect measurement on the pod orbit.

## v2 (after referee 184-1): corrections and the ζ-column fix
Referee 184-1: loop2 model + adjoint ACCEPTED (adjoint rel. err 1e-11); **"ρ(E) ≳ 1 at k = 0,1" REJECTED** — Lanczos ‖E^j‖ are lower bounds and
ρ ≤ ‖E^j‖^{1/j}; ARPACK gives ρ(E₀) ≈ 0.32 (non-normal, eventually contractive) and ρ(E₁, bordered) ≈ 0.998. k = 0 diagnosis REJECTED
(dominant block is E₁₂ ≈ 27, not the diagonal 0.26); FILT = discarded modes, not a bordered design; TB "stale" → "not established".
§1 table's k = 0,1 rows and §2/§4 conclusions are WITHDRAWN and replaced by:

**(a) k = 0: higher odd order works.** ‖E^j‖ (θ = 3) = 1.77 / 0.17 / 0.017 / 1.8e-3 / 1.8e-4 / 1.8e-5 at j = 3/5/7/9/11/13 (N96);
1.73 / 0.18 / 0.019 / 2.1e-3 / 2.2e-4 / 2.4e-5 (N192). **m = 7: ζ₇ ≈ 0.02, σ₇ ≈ 21–24** (grid-stable). This is the gluing only; the k = 0
exterior inverse X̂₀ itself (I2: data-radius non-saturation, ‖K_rr‖ ≈ 2) is a separate open item.

**(b) k = 1: the neutral mode was a modelling omission.** 105's A contains −δΩ(y)·𝒞_{χ₂}ζ with ζ = X((1−χ₁)·Ω-column); loop2 v1 omitted it.
With it (env ZETA=1; E_c = [L,χ₁]u₁ − δΩ[L,χ₂]^ψζ): ‖E^j‖ (θ = 1, N192) = 13.6 / 1.4 / 0.06 / 2.4e-3 / 3.1e-10 at j = 1/3/5/7/13;
N96: 8.98 / 1.05 / – / 4.0e-3 / 4.9e-9. **m = 7: ζ₇ ≈ 2–4e-3, σ₇ ≈ 9.4 (N96) / 19.3 (N192)**. Without ζ: ‖E^25‖ = 12.8 (the reported neutral mode).

**(c) k ≥ 2 (m = 3):** σ₃ = 2.17 (k=2), 1.26 (k=3), 1.06 (k=8), 1.0 (k=16); ζ₃ ≤ 5e-3. N192 k = 2 value is 5e-3 vs 2.3e-6 at N96 — not grid-converged but ≪ 1.

**(d) Budget rerun (bud_budget.py σ_core = 21 shown; referee: use σ_core = 24 → packed-|R| allowance 7.1e-9 / 1.8e-10 / 5.3e-12 (C_core 470 / 3000 / 1.72e4), M 245 / 268 / 289, K 18 / 20 / 21; 161's other constants L = 5.56, Z = 0.5, shares unchanged):**
| C_core | Y_core | packed \|R\| allowance | M_need (f=1 / 1.3) | K_need |
|---|---|---|---|---|
| 470 | 2.3e-10 | 9.3e-9 | 243 / 187 | 18 |
| 3000 | 5.6e-12 | 2.3e-10 | 266 / 205 | 20 |
| 1.72e4 | 1.7e-13 | 7.0e-12 | 287 / 221 | 21 |
vs 161 at σ = 60.5: allowance 8.4e-13 … 1.1e-9, M 257–299. Gain ×8.3 (σ²). Budget improved ×≈6–8 (IND, conditional on Thm 116-1 restated for odd m = 7 with ζ₇ entering Z, and σ_core ≤ 24). Packed |R| is NOT shown comparable across sizes (ydefect.py), and Newton reach at the target size (M ≈ 250–290, K ≈ 20) is unmeasured, so the gap is **not yet reduced to executable items**. The binding items are now: K ≈ 18–21 (pod run is K = 8),
the radial defect at 16,14 (unmeasured), C_core (×1340 spread, pod job trr_core coupled 16), and the certified continuum defect.
Caveat: 161's Z = 0.5 and L are placeholders; with m = 7 at k = 0,1, Thm 116-1 uses σ₇ (not σ₃) — as done here.

## v2 status
| item | status |
|---|---|
| 29 gluing, k ≥ 2 | MEASURED (IND): m = 3, σ₃ ≤ 2.2, ζ₃ ≤ 5e-3 |
| 29 gluing, k = 1 | MEASURED (IND): m = 7 with 105's ζ column, ζ₇ ≈ 2–4e-3, σ₇ ≈ 9–19 (grid-spread ×2) |
| 29 gluing, k = 0 | MEASURED (IND): m = 7, ζ₇ ≈ 0.02, σ₇ ≈ 21–24 |
| 161 rerun | DONE (IND): allowance 7e-12 … 9e-9 packed |R|; M 187–287; K 18–21 |
| I2 (X̂₀ exists/bounded) | OPEN (unchanged; gluing is fine, the inverse itself is not certified) |
| residual gap | budget ×6–8 better (IND, conditional); NOT yet executable: needs 116-1 at m = 7, comparable defect norm, K ≈ 20 Newton reach, radial defect, C_core (×1340), certified defect, I2 |
| joint T⊕Ê (154) | not addressed |

Referee 184-2: ZETA formula + adjoint ACCEPT (adjoint err ~1e-11; with ζ, ρ(E₁) ≈ 0.25, ARPACK). OPEN note: sign/normalisation of BM vs 105 §4's δΩ not checked. σ₇ use AMEND (restate 116-1 for odd m; σ_core ≤ 24 used). 'REDUCED' AMEND (applied). (a), (c) ACCEPT.
