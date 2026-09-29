# FFT_TAIL — tail resolvent: ψ-ω X-norm conversion, time-dependent version with sup_t constants, and k₀ (item ff4-tailnorm, prefix fft_)

Pure mathematics. The only computation was a few seconds of closed-formula evaluation and one 2-D quadrature of ∫W^{-2p}.
There is **no MORNING_RUNS entry**: no small computation closes a gap here. Every missing input is a sup over (t,x) of the
spectral orbit, and that orbit does not exist yet.
Markers: [PROVED] means a complete proof is given here. [INPUT] means a rigorous enclosure must come from the orbit.
[INDICATIVE] means an old floating-point or Re_c number. [OPEN] means not solved.

Setting and notation follow MID_LEMMA1_v2 §0: D = {|x|>1}, ν = 0.04, the normalized L²_T norm, Q = the harmonics |k| ≥ k₀,
H = L²_σ, A = the Stokes operator, B(t)v = (U·∇)v + (v·∇)U, U = e₁ + ū(t,x), and 𝒟 = Q(∂_t+νA+PB)Q.
Constants: a = sup_{t,x}|U|, G_s = sup_{t,x} max(0, −λ_min S), w_∞ := ½ sup_{t,x}|ω_U|.
New constant: G_t := ess sup_{t,x} |∂_t S(t,x)|_op, where S = sym ∇U.

---

## 1. Part (b) first: the time-dependent bound that recovers the steady ½‖ω‖ [PROVED]

### 1.1 Why the naive ∂_t-pairing loses
Steady U: FF_CONSTANTS §6 takes the imaginary part of ⟨(ikΩ−L)v, v⟩. The symmetric part S of ∇U has a real quadratic form, so it
drops out, and only ½ω enters the Y₀ term.

Time-dependent U: MID_LEMMA1_v2 Step 3 bounds |⟨(v·∇)U, ∂_t v⟩| ≤ G s‖∂_t v‖ with G = sup|∇U|_op.
- In 2-D with div U = 0, ∇U = S + ½ωJ, and S has eigenvalues ±λ. The pointwise identity is |∇U|_op = |λ| + ½|ω|.
  (Check: MᵀM for M = [[λ,−w],[w,−λ]] has eigenvalues (λ±w)².) So G = sup(|λ| + ½|ω|).
- On the wall, ∇U = ω τ⊗n, so **G ≥ sup_wall|ω| ≈ 6.35**. MID_LEMMA1_v2 §6 uses G ≈ 3.2, which is ½‖ω‖. **That is an
  under-estimate by about 2×.** With the honest G, Y₀ = 16.0–16.9, and k₀ ≥ 42–45 is needed just for invertibility (table §3, rows A/B).

### 1.2 The fix: integrate the S-part by parts in time
Extra assumption (O4): ∂_t∇U ∈ L^∞, so G_t < ∞. This is true for the orbit, which is analytic in t.
For v ∈ X_Q, t ↦ ⟨S(t)v(t), v(t)⟩_{L²(D)} is absolutely continuous and T-periodic, because S ∈ W^{1,∞}_t L^∞_x and
v ∈ H¹(0,T;L²). Since S is symmetric,

  d/dt⟨Sv,v⟩ = ⟨(∂_tS)v,v⟩ + 2 Re⟨Sv,∂_t v⟩.

Integrating over a period gives

  **Re⟨Sv, ∂_t v⟩_{L²_T} = −½⟨(∂_tS)v, v⟩_{L²_T}**,  so  |Re⟨Sv,∂_t v⟩| ≤ ½ G_t s².        (1.1)

(For complex fields, S is real symmetric, so ⟨Sv,v⟩ is real and the same computation applies. Only real parts enter below.)

The rotational part obeys |⟨½ωJv, ∂_t v⟩| ≤ w_∞ s D, where D := ‖∂_t v‖ and s := ‖v‖.

### 1.3 Theorem T (time-dependent tail resolvent) [PROVED under (O1), (O2), (O4)]
Let φ = ‖f‖ and f = 𝒟v. Take the real part of the ∂_t-pairing. The viscous term integrates to zero (MID_LEMMA1_v2 Step 1b),
so, using (1.1) and the rotational bound,

  D² ≤ (φ + a g + w_∞ s) D + ½ G_t s².

Since D ≥ k₀Ω s (Parseval on Q), we have s²/D ≤ s/(k₀Ω). Hence

  k₀Ω s ≤ D ≤ φ + a g + G_eff s,   G_eff := w_∞ + G_t/(2k₀Ω).        (1.2)

The energy pairing (MID Step 2) gives exactly g² ≤ (G_s s² + φ s)/ν. Put r = s/φ, W := k₀Ω − G_eff and b := a²/ν.
Then (Wr − 1)² ≤ b(G_s r² + r). So, if

  **k₀Ω > Y₀ᵗ := a√(G_s/ν) + w_∞ + G_t/(2k₀Ω)**,

every solution satisfies s ≤ r₊ φ, where r₊ is the larger root of (W² − bG_s)r² − (2W + b)r + 1 = 0:

  **‖𝒟⁻¹‖_{L²→L²} ≤ r₊ = [(2W+b) + √((2W+b)² − 4(W²−bG_s))] / (2(W² − bG_s)),**
  **‖∇v‖ ≤ (√(G_s/ν) r₊ + √(r₊/ν)) φ,   ‖∂_t v‖ ≤ (1 + a‖∇v‖/φ + G_eff r₊) φ,**

and ν‖Av‖ ≤ φ + ‖∂_t v‖ + a‖∇v‖ + G s with the crude G, since this line is only a graph bound.

r₊ is the sharp consequence of these two inequalities. It is never worse than either relaxation:
- MID's C_f/(k₀Ω − Y₀), which is the tangent-line bound on √;
- FF §6's Young/ε form. That form is strictly worse; FF's 85 at k = 36 is an artefact of the ε-split, and MID's form gives 4.3 there.

Existence follows from the method of continuity exactly as in MID_LEMMA1_v2 §3. For τ ∈ [0,1], G_s, w_∞ and G_t all scale by τ ≤ 1,
so the a-priori bound is uniform in τ. The steady case (G_t = 0) reproduces FF §6 with ½‖ω‖, so Theorem T contains it.

The pairing is rigorous and nothing is sketched:
- (1.1) needs only the absolute continuity of ⟨Sv,v⟩, via the product rule in H¹(0,T;L²) × W^{1,∞}.
- The viscous identity is Lions–Magenes (MID Step 1b).
- The transport term U·∇v is bounded by a g. No cancellation of it is used or needed.

**Cost of time dependence:** only G_t/(2k₀Ω). For k₀Ω ≈ 16, G_t = 2 gives +0.06, and G_t = 5 gives +0.16.

---

## 2. Part (a): conversion to the certificate's ψ-ω norms

### 2.1 Solution side: an exact isometry [PROVED]
For v ∈ H¹₀(D) ∩ H, write v = ∇^⊥ψ, with ψ = ∂_nψ = 0 on the wall and ω = curl v. Then:
- ‖∇ψ‖ = ‖v‖.
- **‖ω‖ = ‖∇v‖ exactly.** The identity ‖∇v‖² = ‖div v‖² + ‖curl v‖² holds on C_c^∞ by two integrations by parts, and extends to
  H¹₀ by density. This replaces the "‖ω‖ ≤ √2‖∇v‖" of MID §7 and ROUTE_B round 6 (a factor √2 saved).

So the ψ-ω tail norm (‖∇ψ‖² + ‖ω‖²)^{1/2}, harmonic-wise in L²_T, **equals** ‖v‖_{H¹}. There is no conversion constant.

The graph term ‖∇ω‖ satisfies |∇ω| = |Δv| pointwise, and Δv = −Av + ∇p_S (the Stokes pressure). So ‖∇ω‖ ≤ ‖Av‖ + ‖∇p_S‖.
A bound ‖∇p_S‖ ≤ C_S‖Av‖ on the exterior of the disk is needed for this. **[OPEN]** It is explicit per angular mode m, but it is not written.

### 2.2 Data side [PROVED as an equivalence]
The ψ-ω tail row with data g is equivalent to the velocity tail problem with data f ∈ QL²_T(H), g = curl f.
- ⇒: if Lv = f, then curl gives the ω-equation, and ψ = ∂_nψ = 0 is the no-slip condition.
- ⇐: curl(Lv − f) = 0 with Lv − f ∈ L². A curl-free L² field on the exterior of the disk is a gradient, because the only other
  harmonic field, ∇θ, has |∇θ| = 1/r and is not in L²(D). So Lv − f = ∇p, and Leray projection gives 𝒟v = Qf.

**Hence the tail Y-norm should be defined as ‖f‖_{L²_T}, the velocity form of the data**, not a vorticity-based norm. The ψ-ω
certificate does not need to invert curl, because the coupling data arrive in divergence form: 𝒞h = QP[(ū·∇)h_v + (h_v·∇)ū].

### 2.3 The finite → tail coupling c = ‖𝒞‖ in the certificate norms [PROVED given the inputs]
The e₁ part preserves k, so Q kills it on the finite range (|k| < k₀). Use the X pointwise bounds |h_{v,k}| ≤ C_BS W⁻¹ n_k(h) and
|∇h_{v,k}| ≤ C_∇ W⁻² n_k(h), and likewise for ū_j with n_j(x̄). Also use n_k ≤ ρ^{−|k|}‖h‖. Then

  c ≤ 2 Σ_{j≥1} ρ^{−(k₀−j)} · 2 C_BS C_∇ ‖W⁻³‖_{L²(D)} · n_j(x̄),   with ‖W⁻³‖_{L²(D)} = 0.584 and ‖W⁻²‖_{L²(D)} = 1.72.

(Both norms are over r ≥ 1; D_R with R = 100 gives 0.583 and 1.58. These are floating quadrature values; closed-form upper bounds
are routine but not written.) With ρ = 1 this is O(1) and not small: harmonic k₀−1 couples to k₀ through ū₁. So the Schur product
must be closed by d = ‖𝒟⁻¹‖ being small, not by c.

### 2.4 The tail → finite coupling ℬ [OPEN; this is ASM G1/G2, restated sharply]
ℬq = P[(ū·∇)q + (q·∇)ū] lands in the finite-side Y, which is pointwise sup W³. Pointwise values of (q·∇)ū_j are not controlled by
q ∈ H¹ in 2-D (H¹ ⊄ L^∞), so **E_ts: H¹_tail → sup-W³ is infinite**. Two ways out, neither proved:
- (i) Measure 𝒜⁻¹ℬ as one composite map. 𝒜⁻¹ smooths, but its bound from L²-type data would be a new certificate row.
- (ii) Put the tail data of ℬ into a weighted-L² component of the finite Y, which changes the finite certificate norm.

**Until one of these is written, Theorem T and §2.1–2.3 give d and c in certificate-compatible norms, and b is not defined.**

---

## 3. k₀ for a Schur tail constant of order 1
All inputs are INDICATIVE: a = 1.18, G_s = 2.84, ½‖ω‖ = 3.175, Ω = 0.38249, ν = 0.04 (field values at Re_c, not sup_t of the orbit).
Each entry is r₊ / ‖𝒟⁻¹‖_{L²→H¹}.

| inputs | Y₀ᵗ | k₀=36 | 38 | 40 | 42 | 44 | 45 | 48 | 50 |
|---|---|---|---|---|---|---|---|---|---|
| **C1** Theorem T, G_t = 2 | 13.18 | 4.7/51 | 2.0/24 | **1.25/16** | 0.90/12 | 0.70/10 | 0.63/9.3 | 0.48/7.6 | 0.42/6.8 |
| **C2** as C1, but G_s = 3.175 (wall-consistent: G_s ≥ ½ sup_wall|ω|) | 13.75 | 292/2705 | 3.4/39 | 1.7/21 | **1.10/15** | 0.82/12 | 0.72/11 | 0.53/8.4 | 0.45/7.4 |
| **C3** orbit-sup stress test: a = 1.25, G_s = ½‖ω‖ = 3.5, G_t = 5 | 15.36 | FAIL | FAIL | FAIL | 3.7/44 | 1.75/23 | **1.38/19** | 0.84/12.5 | 0.66/10 |
| A: naive ∂_t-pairing, G = G_s + ½‖ω‖ | 15.96 | FAIL | FAIL | FAIL | 25.7/243 | 3.1/35 | 2.1/25 | 1.1/14.5 | 0.82/11.5 |

Reading of the table:
- **r₊ ≤ ~1 (L²):** k₀ = 40 (C1), 42 (C2), 45–46 (C3). This confirms the expected **k₀ ≈ 40–45**, with 48 safe against a
  plausible rise of the sup_t constants.
- **The H¹ constant (the actual X_tail norm) has a floor.** ‖∇v‖ ≥ √(r₊/ν) comes from the φs term. So ‖𝒟⁻¹‖_{L²→H¹} ≈ 5√r₊ +
  8.4 r₊ reaches ≤ 10 only at k₀ ≈ 44 (C1), 46 (C2), 50 (C3). Whether "order 1" must hold in L² or H¹ depends on how κ is chosen
  in the Schur max-norm. κ rescales b and c but not the product θ = a b c d, so the relevant number is θ, which needs b (§2.4, OPEN).
- The inconsistency in the INDICATIVE inputs (G_s = 2.84 < ½ sup_wall|ω| = 3.175, if the vorticity max is on the wall) moves the
  answer by about 2 in k₀. It must be resolved by the orbit enclosures.

---

## 4. Status
- **PROVED:**
  - Theorem T: the time-dependent tail resolvent with sup_t constants and a rigorous ∂_t-pairing. It recovers the steady ½‖ω‖
    at the cost of G_t/(2k₀Ω). The bound r₊ is sharp for this argument.
  - The exact isometry of ‖v‖_{H¹} with (‖∇ψ‖² + ‖ω‖²)^{1/2}.
  - The equivalence of the ψ-ω tail row with the velocity tail problem (data norm ‖f‖_{L²_T}).
  - The formula for c.
- **CORRECTIONS:**
  - MID_LEMMA1_v2 §6 uses G ≈ 3.2, but with its own definition G = sup|∇U|_op ≥ sup_wall|ω| ≈ 6.35 (fixed by Theorem T).
  - FF §6's tail resolvent (85 at k = 36) is loose by the ε-split. The sharp value is r₊ = 4.2 on FF's own steady inputs.
- **INPUT (from the spectral orbit):** a, G_s, w_∞, G_t as sup_{t,x} enclosures, n_j(x̄), C_BS, C_∇.
- **OPEN:**
  - ℬ: tail → sup-W³ is unbounded (§2.4), so b and θ are undefined.
  - The Stokes-pressure constant for the ‖∇ω‖ graph term.
  - Rigorous closed-form bounds for ‖W⁻ᵖ‖_{L²}.
  - The DtN transfer (MID §5.3, T1–T3).
- **MORNING_RUNS:** no entry. No small computation closes any of these gaps.
