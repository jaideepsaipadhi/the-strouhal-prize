# mid_k0Fh_HARMONICS — Lemma 1 of mid_k0F_FNORM for all orbit harmonics (item mid-k0F-harmonics, prefix mid_k0Fh_)
This is pure math. Nothing was run and there is no MORNING_RUNS entry. It answers referee caveat C2 on mid-k0-Fnorm (MIDDLE_LOG).
Notation follows ASM_THEOREM §8.3/§8.4/§9.1: W² = (1+r)(1+d), ρ ≥ 1, and all sups are over r ≥ R (whole-plane scope, as in K0N/K0F/GRADOUT).

## 0. Setup
Orbit: ū = e₁ + Σ_j v̄_j e^{ijs}, ω̄ = Σ_j ω̄_j e^{ijs}, with v̄_j = ∇^⊥ψ̄_j and v̄_{−j} = conj(v̄_j).
Perturbation: h = Σ_m h_m e^{ims}, h_m = ∇^⊥ψ_m, and ω_h = Σ_m ω_{h,m} e^{ims}.
Every harmonic of a divergence-free field is divergence-free, since div commutes with the Fourier projection in s. So div v̄_j = div h_m = 0 for all j and m.
Linearized flux: g = ū'ω_h + hω̄, where ū' = ū − e₁ (the e₁ part sits in the Oseen operator). Its k-th harmonic is
  (∇·g)_k = Σ_{j∈J} [ v̄_j·∇ω_{h,k−j} + h_{k−j}·∇ω̄_j ].
J is the set of orbit harmonics NOT absorbed into the linear operator of row k:
- (J-a) The k = 0 operator is Oseen about e₁ (GRADOUT/K0N convention). Then J = ℤ, and j = 0 is included, with v̄₀ = u_s − e₁ and ω̄₀ = ω_s.
- (J-b) The operator linearizes about the steady part. Then J = ℤ∖{0}.
The old Lemma 1 used J = {±1}. That is exact only if the orbit ansatz has v̄_j = 0 for |j| ≥ 2 and j = 0 is absorbed.
The phase term h_Ω ∂_s ω̄ contributes i k h_Ω ω̄_k to row k. It VANISHES identically at k = 0, so F₀ contains no Ω-term. For k ≠ 0 it is the c·d term of §9.1 and is not part of ∇·g.

## 1. Orbit numbers
  ā_j := sup_{r≥R} W|v̄_j| (= sup W|∇ψ̄_j|),  b̄_j := sup_{r≥R} W²|∇ω̄_j|,
  abar := Σ_{j∈J} ρ^{|j|} ā_j,  bbar := Σ_{j∈J} ρ^{|j|} b̄_j,
  â := max_{j∈J} ρ^{−|j|} ā_j ≤ abar,  b̂ := max_{j∈J} ρ^{−|j|} b̄_j ≤ bbar.
Perturbation seminorms (§9.1, with ρ): a(h) = Σ_m ρ^{|m|} sup W|∇ψ_m| and b(h) = Σ_m ρ^{|m|} sup W²|∇ω_{h,m}|.
Both are finite (ℓ¹ sums) under the orbit's analyticity in s, which the forward team must certify as a finite-K sum plus a tail.

## 2. Lemma 1' (all harmonics) [PROVED]
Pointwise: W³|v̄_j·∇ω_{h,m}| ≤ (W|v̄_j|)(W²|∇ω_{h,m}|), and W³|h_m·∇ω̄_j| ≤ (W|h_m|)(W²|∇ω̄_j|). Hence, for each k,
  F_k := sup_{r≥R} W³|(∇·g)_k| ≤ Σ_{j∈J} [ ā_j β_{k−j} + α_{k−j} b̄_j ],
with α_m = sup W|∇ψ_m| and β_m = sup W²|∇ω_{h,m}|.

(i) Single output k = 0 (what GRADOUT consumes). Write ā_j β_{−j} = (ρ^{−|j|}ā_j)(ρ^{|j|}β_{−j}). Then
  **F₀ ≤ â·b(h) + a(h)·b̂ ≤ abar·b(h) + a(h)·bbar ≤ max(abar, bbar)·‖h‖_X**   (‖h‖_X ⊇ a + b).
(ii) All outputs, Y norm. Use ρ^{|k|} ≤ ρ^{|j|}ρ^{|k−j|} (triangle inequality, ρ ≥ 1) and Young's inequality on ℓ¹(ℤ). Then
  **Σ_k ρ^{|k|} F_k ≤ abar·b(h) + a(h)·bbar.**
(iii) Single output k ≠ 0 (what Lemma 2 of FNORM consumes, pointwise W³ data): F_k ≤ ρ^{−|k|}(abar·b + a·bbar).

The proof uses only the triangle inequality, the pointwise product of weights and the ℓ¹ convolution bound. There is no truncation, so C2 is settled.

## 3. Comparison with the old Lemma 1 (J = {±1}, ρ = 1)
- Old: F ≤ 2(ā₁ b + a b̄₁).
- New (i): with â = ā₁ and b̂ = b̄₁, F₀ ≤ ā₁ b + a b̄₁. This is a FACTOR 2 SHARPER than the old bound, because β₁ + β_{−1} ≤ b already.
- abar = 2ā₁ reproduces the old bound exactly, so the old bound is correct but loose.
- The composite coefficient 650·2max(ā₁, b̄₁) of FNORM §3 becomes 650·max(â, b̂).
- With higher harmonics and ρ = 1: â = max_j ā_j. The coefficient is governed by the LARGEST harmonic, not the sum, as long as only k = 0 is consumed.
- For ρ > 1 the higher harmonics are damped by ρ^{−|j|} in (i). In (ii) they are amplified by ρ^{|j|}, and that is where abar/bbar (sums) are unavoidable.

## 4. Which norm GRADOUT consumes [DECIDED]
GRADOUT (mid_k0grad_GRADOUT) is the k = 0 inverse. It consumes the SCALAR
  F = F₀ = sup_{r≥R} W³ |Σ_{j∈J}(v̄_j·∇ω_{h,−j} + h_{−j}·∇ω̄_j)|,
which is the pointwise sup of the k = 0 harmonic only. It is NOT the ρ-summed Y norm.
Its output coefficient on ‖h‖_X is therefore K_F·max(â, b̂), with K_F = 650 at R = 200.
Use (ii) only for the k ≠ 0 rows collectively, with Lemma 2 applied per k: C_grad(k)·F_k, and Σ_k ρ^{|k|}C_grad(k)F_k ≤ sup_{k≠0} C_grad(k)·(abar b + a bbar).
Recall that C_grad(±1) ≤ 467 is FLOAT, and C_grad(|k|≥2) ≤ C_grad(1) is asserted but not tabulated (FNORM caveat C5). Until C5 is closed, the budget must use sup_k C_grad(k), and it is NOT proved that this sup is 467.
Under convention (J-a), j = 0 enters â, b̂ with ā₀ = sup W|u_s − e₁| and b̄₀ = sup W²|∇ω_s|. These are k = 0 wake numbers, O(1) in the far field, not small. They then dominate max(â, b̂). This strongly favours convention (J-b), with the steady part moved into the k = 0 operator. That in turn requires GRADOUT's kernel to be the Oseen kernel about e₁ plus a perturbative steady term, which is an asm_ decision.

## Status
- PROVED:
  - Lemma 1' (i)–(iii) for arbitrary orbit harmonic content, with ρ ≥ 1.
  - The factor-2 sharpening of the old Lemma 1.
  - The vanishing of the Ω-term at k = 0.
  - The norm GRADOUT consumes: the pointwise k = 0 sup F₀.
- MISSING:
  - the orbit numbers ā_j and b̄_j for all j∈J, with a tail bound for |j| > K (forward team);
  - the j = 0 convention choice (asm_);
  - C_grad(|k|≥2) tabulation (FNORM C5);
  - the cylinder/DtN correction (FNORM C3).
- ESTIMATED: under (J-a), ā₀ and b̄₀ = O(1) would make K_F·max(â, b̂) ~ 650. This is not quantified.
