# MID_HW_FULL — (H_W) for the full time-dependent S = S₀ + S̃, and Theorem J with μ = μ₀ − κ_W (item mid-hw-full, prefix mid_hwfull_)

Pure mathematics. Answers referee caveat 1 of mid-coer-schur (MIDDLE_LOG). The only computation is a closed-form formula evaluation (mid_hwfull_numbers.py, under 1 s). No MORNING_RUNS entry.
Standing user direction (all 15 agents): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## 0. Notation (as in MID_COER_SCHUR §0)
- S = sym∇U = S₀ + S̃, where S₀ = sym∇U₀ (steady) and S̃ = sym∇Ũ (harmonics l ≠ 0).
- W = V_Λ^{⊥a} ⊗ {|k| < k₀} = ⊕_{|k|<k₀} W_k, with W_k := {e^{ikΩt} φ : φ ∈ V_Λ^{⊥a}}. This is valid because V = V_Λ ⊗ {|k|<k₀} is a tensor product and a(·,·) is diagonal in k.
- Σ(x) := sup_t |∇Ũ(t,x)| (any matrix norm ≥ the operator norm; Frobenius by default), and κ_W := sup_{w∈W} ∫∫Σ|w|² / ‖∇w‖².
- **Per-harmonic hypothesis (H_W⁰)** (Lemma C′ of MID_COERCIVE; X2 of mid_coerx for k ≠ 0): for every k with |k| < k₀ and every φ ∈ V_Λ^{⊥a} (complex), ν‖∇φ‖² + Re∫ φ̄·S₀φ ≥ μ₀‖∇φ‖². This is a statement about S₀ only.

## 1. Lemma HW (full (H_W)) [PROVED, conditional on (H_W⁰)]
For all w ∈ W:  ν‖∇w‖² + Re∫∫ w̄·S w ≥ (μ₀ − κ_W)‖∇w‖².
(Also Re⟨∂_t w, w⟩ = 0, so equivalently Re⟨(∂_t + νA + B)w, w⟩ ≥ (μ₀ − κ_W)‖∇w‖², since Re⟨(U·∇)w, w⟩ = 0.)

*Proof.* Write w = Σ_k e^{ikΩt} w_k with w_k ∈ V_Λ^{⊥a}.
1. S₀ part. S₀ is time-independent and real symmetric. Parseval in t (normalised time average) gives ∫∫ w̄·S₀w = Σ_k ∫ w̄_k·S₀w_k, and ‖∇w‖² = Σ_k‖∇w_k‖². Applying (H_W⁰) to each k and summing gives ν‖∇w‖² + Re∫∫ w̄·S₀w ≥ μ₀‖∇w‖².
2. S̃ part. Pointwise |w̄·S̃w| ≤ |S̃|_op|w|² ≤ |∇Ũ|_op|w|² ≤ Σ|w|². (The symmetric part has operator norm ≤ that of the full matrix, which is ≤ its Frobenius norm.) Hence |∫∫ w̄·S̃w| ≤ ∫∫Σ|w|² ≤ κ_W‖∇w‖², by the definition of κ_W.
3. Subtract. ∎
- **Remark (sharpening, PROVED).** div Ũ = 0 means S̃ is traceless symmetric 2×2, so |S̃|_op = |S̃|_F/√2 ≤ |∇Ũ|_F/√2. With Σ in Frobenius norm, the loss is κ_W/√2. The cross term 2|∫∫w̄·S̃q| ≤ 2eXZ of (3.1) gains the same factor. The 𝓗q·(∇Ũ)w term does not, because it has the full ∇Ũ. Below the unsharpened κ_W is used (conservative).
- Only harmonics |l| ≤ 2(k₀−1) of Ũ enter step 2. A truncated Σ may be used there, but not in e.
- **Consequence:** (H_W) of MID_COER_SCHUR holds with μ := μ₀ − κ_W and needs κ_W < μ₀. This replaces the §5 phrase "κ_W ≤ ν − μ", which conflated ν with μ₀. The correct requirement is **κ_W < μ₀ (≤ ν)**.

## 2. Theorem J with μ = μ₀ − κ_W [PROVED, conditional on (H_W⁰), T1–T3, (V)]
The (3.1) proof goes through verbatim with μ = μ₀ − κ_W. κ_W now enters twice: in μ, and in e = √(κ_W G̃).
- (3.1) Φ ≥ (μ₀−κ_W)X² + νY² + m_λZ² − λaYZ − c_λXZ, with m_λ = λ(k₀Ω−G) − G_s and c_λ = 2e + λ(ã+e).
- (3.2) Sufficient condition (referee caveat 2: "iff" only for the lower form):
  k₀Ω > Y₀^T = G + e(ã+e)/(μ₀−κ_W) + 2√((G_s + e²/(μ₀−κ_W))·((ã+e)²/(4(μ₀−κ_W)) + a²/(4ν))).
- (3.3) c_* < μ₀ − κ_W, and τ_T = √(1+λ²)/c_* ≳ 1/(μ₀−κ_W).
- Monotonicity [PROVED]: Y₀^T is increasing in κ_W (both e and 1/μ increase), and it blows up as κ_W ↑ μ₀.
- §4 of MID_COER_SCHUR: only τ_T changes (through c_*). In the outer q ≈ 2δ_V ε_W Φ_VΦ*_V · μ₀/(μ₀−κ_W), so the cost is the factor μ₀/(μ₀−κ_W).

## 3. Numbers (INDICATIVE; a=1.18, G=3.2, G_s=2.83, ν=0.04, Ω=0.3825 as before; ã, G̃, μ₀, κ_W are GUESSES) — mid_hwfull_numbers.py
| μ₀ | κ_W | μ | ã=0.2,G̃=0.5 | 0.2,1.5 | 0.4,0.5 | 0.4,1.5 |
|---|---|---|---|---|---|---|
| 0.02 | 0.002 | 0.018 | k₀>37 | 38 | 40 | 43 |
| 0.02 | 0.005 | 0.015 | 39 | 43 | 44 | 50 |
| 0.02 | 0.01 | 0.010 | 44 | 55 | 53 | 68 |
| 0.03 | 0.005 | 0.025 | 37 | 40 | 40 | 44 |
| 0.03 | 0.01 | 0.020 | 39 | 45 | 44 | 51 |
- √(1+λ*²) stays in 1.11–1.18.
- The old §5 table (μ = 0.02 and e with κ_W = 0.02) corresponds to μ₀ = 0.04 = ν. That is not achievable from Lemma C′, so the old table was optimistic in μ and pessimistic in e. The corrected values of the needed k₀ are in the same 37–68 range.

## 4. Status
- PROVED: Lemma HW (reduction of the full (H_W) to per-harmonic (H_W⁰) with loss κ_W, or κ_W/√2 in the Frobenius convention); Theorem J re-stated with μ = μ₀ − κ_W; the corrected constraint κ_W < μ₀.
- CONDITIONAL (unchanged): (H_W⁰) at k=0 on the uncut exterior [OPEN, mid_coerx]; T1–T3 [PLAUSIBLE]; (V); referee caveat 3 (adjoint B* check) is not addressed here.
- INPUTS needed: μ₀ (the Lemma C′ eigen-solve), κ_W (a weighted Rayleigh quotient on W — needs Σ from the orbit), ã, G̃. None exist yet, so no run can close this, and there is no MORNING_RUNS entry.
