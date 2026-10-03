# 260. Ring constants at the C² cut; the z_K Y_e slots (e-row, E_ee^tail); exterior K* with all C² constants

> **2026-10-01 — v67: production BC is DTN (309); 0F statements superseded.**

Inputs: 222 (C_χ/Λ_S route, Y_c test space), 230 (Π_i, rank-one S₂ structure), 231 (X_A, Lemma W′, regional Λ), 240 (c₁, 0F), 241 (§1 leak, §2 z_K, Λ₀/Λ₀′), 249 (c_z, Barta certificate, sweep249) + Referee 240/241/249; 105 §2 (Y_e = SPLIT flux ⊕ Ω-class ⊕ λ_𝒪 L²(𝒪), 𝒪 = [20, 50]); 83/12 (n(·), N(·)); 244 (C² convention: s = 6t⁵ − 15t⁴ + 10t³).
C² constants of s: sup s′ = 15/8, sup |s″| = 10/√3 = 5.7735, sup |s‴| = 60 (C¹ cubic: 3/2, 6, 12).

New scripts (scripts/), all `OMP_NUM_THREADS=1`:
- `c1_260_arb.py`: c1_240 with a general ramp polynomial. Run `CUT=5 python3 c1_260_arb.py 30`, 1 s. `CUT=3` reproduces 240 to all digits.
- `leak260_arb.py`: leak241 with the ramp and the tail's sup s′ parametrised. Run `CUT=5 python3 leak260_arb.py 20 600`, < 1 s. `CUT=3` reproduces 241.
- `cchi260_arb.py`: tail209's C_χ route plus the T2/T3 ring sups for a general cut. Run `CUT=5 python3 cchi260_arb.py`. `CUT=3` reproduces 4.12992/1.19359.
- `zk260_arb.py`: the z_K slot constants. Generalised Barta certificate plus closed forms. Run `CUT=5 python3 zk260_arb.py 600 6 30`, 35 s.
- `sweep260.py`: sweep249 with all C² constants and the new slots. Run `python3 sweep260.py 0.4355`, 20 s. Its first row reproduces 249.
- `pi1zk249_arb.py 5 600` was rerun: c_z unchanged.

## 0. Verdict
| item | value (C²) | was (C¹) | status |
|---|---|---|---|
| c₁ = sup_m ‖Π₁‖_m (S₂ data, Y_c) | **v67 DTN: 1.41259776637 ± 1.1e-12** (309; ‖Π₂‖₀ 1.6028693). 0F (superseded): 1.34647429487 ± 3.1e-12 (m = 0); m ≥ 1 ≤ 1.047021; m ≥ 31 ≤ 1.04545 | 1.34235915305 | **CLOSED (arb)** |
| c₁, free edge m = 0 (DtN proxy) | 1.41259776637 ± 1.1e-12 | 1.40899 | CLOSED (arb), reference |
| sup_m ‖Π₂‖_m | **1.5020171** (m = 0) | 1.4961484 | **CLOSED (arb, m ≤ 20 + Lemma 241-T)** |
| e-row coefficient κ·‖χ̃₂′‖ | **v67 DTN: 0.194099 λ_𝒪** (309). 0F (superseded): 0.202013 λ_𝒪 (m = 0; m ≥ 1 ≤ 0.191869; m ≥ 21 ≤ 0.01212) | 0.185148 | **CLOSED (arb)** |
| c_z (Π₁ of z_K·1_{r<ρ_b}, L²→Y_c) | **12.8852** (rerun: 12.885114 ± 1.4e-5) | 12.8348 | CLOSED (249) |
| C_χ ext S₂ / core S₁ | **4.79775 / 1.36497** (Λ_S 16.497 / 46.213, unchanged) | 4.12992 / 1.19359 | **CLOSED (arb, tail209 route)** |
| ring sups ext (c1s, ‖∇²χ‖, ‖Δχ‖, ‖∇Δχ‖) | 0.514201, 0.459924, 0.434214, 1.28093 | 0.411361, 0.471816, 0.451248, 0.292626 | CLOSED (closed forms) |
| (2a) e-row of E_ce^tail: ‖Π₂(z_K·1_{r<ρ_b})‖_{Y_e} ≤ λ_𝒪 e_z‖z_K‖_{L²} | **e_z = 3.7645** (m = 1) | — | **CLOSED (arb m ≤ 6 + proved tail)** |
| (2b) c-row of z_K·1_{r≥ρ_b} | **c_ee = 12.0415** (m = 1, exact rank-one) | — (never counted) | **CLOSED (arb m ≤ 30 + proved tail)** |
| (2b) E_ee^tail, loc slot: ‖f^loc‖ ≤ ‖z_K‖_{[ρ_b,50]} + e_out‖z_K‖_{r≥ρ_b} | **e_out = 3.6097** (m = 1) | — | **CLOSED** (constant) |
| (2b) E_ee^tail, flux/Ω-class slot on r ≥ 50 | needs sup W\|u₂\| of the tail solution | — | **OPEN (structural)**, §2.4 |
| (3) exterior K*, x·y ≤ 2.5 | **v67 DTN: 1.5175·10⁶ (W2) / 2.3658·10⁶ (W0)**; x·y ≤ 2.0: 2.3118·10⁶ / 3.6203·10⁶ (309). 0F (superseded): 1.394·10⁶ / 2.170·10⁶ | 7.86·10⁵ / 1.22·10⁶ | **REDUCED** (float sweep, pol_k16, S1–S3, flux slot OPEN) |
| (3) Δw_ee^tail (loc slots) at K* | **≤ 0.382 λ_𝒪 (W2) / 0.336 λ_𝒪 (W0)**, i.e. 0.153 / 0.135 at λ_𝒪 = 0.4 | — | REDUCED (+ OPEN flux part) |

## 1. Item 1: constants at the C² cut
### 1.1 c₁, ‖Π₂‖, e-row (partition ramp χ̃₂ = s(t), t = ln(r/ρ_a)/L on [28.9, 34.7])
- Only the ramp polynomial changes: S3 → [0, 0, 0, 10, −15, 6], and its derivative feeds the poly-exp integrals. Everything else in 240/241 is verbatim:
  - the closed forms and the 2×2 quotient formula;
  - the m-tail lemmas. 241-T only uses χ̃₂ ≤ 1 for g_m, and its loc bound now uses sup s′ = 15/8.
- CUT = 3 reruns of both scripts reproduce 240/241 to every printed digit, so the code change is isolated.

| m | κ_m | g_m (C²) | ‖Π₂‖_m | ‖Π₁‖_m | κ·loc |
|---|---|---|---|---|---|
| 0 (0F) | 0.028836533 | 52.087299 | **1.5020171** | **1.34647429487 (exact)** | **0.202013** |
| 0 (free) | 0.027706890 | 57.850930 | 1.6028693 | 1.41259776637 (exact) | 0.194099 |
| 1 | 0.612827 | 1.3812013 | 0.846437 | ≤ 1.047021 (240 route) / ≤ 1.210948 (241 route) | 0.191869 |
| 2 | 15.25543 | 0.0440234 | 0.671596 | ≤ 1.0000517 | 0.151171 |
| ≥ 21 (tail) | | | ≤ 0.02475 | ≤ 1.0248 | ≤ 0.01212 |
| ≥ 31 (240 tail) | | | ≤ 0.04545 | ≤ 1.04545 | |

- The C² ramp is steeper in the middle (sup s′ 1.875 against 1.5). Hence g₀ rises by 0.39 % and c₁ by 0.31 %.
- sup is attained at m = 0 in every column.

### 1.2 Ring cut on S₂ = [20, 24] (ext) and S₁ = [37, 50] (core), χ = 1 − s(log)
- Using tail209's route: C_χ ≤ √(c₁² + c₂²), with
  - c₁ = ‖Δχ‖_S √(log a/2π),
  - c₂ = 2 sup|χ′| + sup|Δχ| (∫_S r log(r/a))^{1/2},
  - ‖Δχ‖²_S = 2π(a²L³)⁻¹ ∫₀¹ s″² e^{−2Lt} dt, evaluated by acb.integral.
- The T2/T3 sups:
  - |χ′| ≤ s₁/(aL);
  - |∇²χ| ≤ (s₂/L + s₁)/(a²L);
  - |Δχ| ≤ s₂/(aL)²;
  - |∇Δχ| ≤ (s₃/L + 2s₂)/(a³L²), from Δχ = −s″/(rL)².

| ring | C_χ | c₁ / c₂ | ‖Δχ‖_S | c1s | hess | lap | dlap |
|---|---|---|---|---|---|---|---|
| ext S₂, C² | **4.79775** | 4.21324 / 2.29498 | 6.10176 | 0.514201 | 0.459924 | 0.434214 | **1.28093** |
| ext S₂, C¹ | 4.12992 | 3.53284 / 2.13899 | 5.11637 | 0.411361 | 0.471816 | 0.451248 | 0.292626 |
| core S₁, C² | **1.36497** | 1.11546 / 0.786699 | 1.47142 | 0.168299 | 0.0510643 | 0.0465157 | 0.0459046 |
| core S₁, C¹ | 1.19359 | 0.938847 / 0.737037 | 1.23844 | 0.134639 | 0.0519794 | 0.0483406 | 0.011291 |

- C_χ rises by 16 % (ext) and 14 % (core), driven by ∫s″² = 120/7 against 12. Since T1 ∝ C_χ and T1 is ≥ 99.8 % of E at K*, **this is the main cost of the C² cut**.
- dlap grows ×4.4 (s‴ = 60), but it enters only T2·ν·Ψ₀, which is negligible.
- Unchanged:
  - **Lemma P** (α 10.28, β̂ 5.72; core 26.05/13.56/14.50). Its smoothstep is a proof-internal boundary-layer test function, not the frozen-ring cut χ, so the convention does not reach it. If a referee wants it C² as well, rerun `lemmap214.py` with s swapped; this is not done.
  - Λ_S (independent of the cut).

## 2. Item 2: the Y_e slots of z_K
Setting:
- z = z_K at one harmonic, per angular mode m. Pz = ∇^⊥ψ with ψ(1) = 0.
- Since ‖z‖_{L²} ≥ ‖∇ψ‖, we write E := ‖∇ψ‖² (per 2π).
- Modes are L²-orthogonal and every slot below is L²-based, so sup_m is legitimate.
- Split, by linearity and with no overlap: **z_K = z_K·1_{r<ρ_b} + z_K·1_{r≥ρ_b}**. This replaces 105's overlapping "1_{r<ρ_b} / 1_{r≥ρ_a}" bookkeeping; see §2.5.

### 2.1 Representatives in 𝒪 (PROVED)
**(a) supp z ⊂ [20, ρ_b].** Here Π₂z = ∇^⊥(χ̃₂ψ), and ψ is harmonic on r ≥ ρ_b. For m ≥ 1, ψ = ψ(ρ_b)(ρ_b/r)^m there.
- Let h be the single-valued harmonic conjugate (m ≠ 0), so ∇h = ∇^⊥ψ and |h| = |ψ|. Let η be radial with η(ρ_b) = 0 and η(50) = 1.
- Then f := Π₂z − ∇(ηh) is supported in [ρ_a, 50] ⊂ 𝒪, and f ≡ Π₂z mod single-valued gradients.
- f = f_A + f_B:
  - f_A = χ̃₂∇^⊥ψ + ψ∇^⊥χ̃₂ on [ρ_a, ρ_b];
  - f_B = (1−η)∇^⊥ψ − h∇η on [ρ_b, 50].
- m = 0: ψ₀ ≡ 0 on [1, 20] (single-valued Leray q, 249) and ψ₀ is constant on r ≥ ρ_b. So f = f_A and there is no ψ(20) or outer term.
- Bounds:
  - ‖χ̃₂∇^⊥ψ‖ ≤ √(E − E_bd), where E_bd := mψ(ρ_b)² is the energy of the outer harmonic;
  - ‖χ̃₂′ψ‖ ≤ b√E, with b := μ⁻¹ᐟ², μ = inf E/∫χ̃₂′²ψ²r;
  - ‖f_B‖ ≤ (1 + c_out)√E_bd. With the optimal η (weight r^{1−2m}): **c_out(m)² = 2/((50/ρ_b)^{2m} − 1)**, giving 1.3632 / 0.7772 / 0.5016 for m = 1/2/3.
- The pieces f_A and f_B have disjoint supports. Put σ² := 1 − E_bd/E. Then
  **e_m² ≤ max_{σ∈[0,1]} [(1 − c²)σ² + 2bσ + b² + c²]**, c = 1 + c_out. This has a closed-form maximiser (endpoints, or σ* = b/(c² − 1)).
  For m = 0: e₀ ≤ 1 + b.

**(b) supp z ⊂ {r ≥ ρ_b}.** Now ψ is harmonic on [1, ρ_b]: ψ = c h_m, with h_m = r^m − r^{−m}, and its conjugate has |h| = |c|(r^m + r^{−m}).
- m = 0: ψ₀ ≡ 0 on [1, ρ_b], so Π₁z = 0.
- **c-row:** Π₁z = ∇^⊥(χ̃₁ψ), and ‖·‖_{Y_c,m} = dist_{L²(1,100)}(χ̃₁ψ, span r^{±m}) (249 §1.1). With E ≥ a_m(ρ_b)|c|²h_m(ρ_b)², the ratio is **rank one and exact**:
  c_ee(m) = dist(χ̃₁h_m, span r^{±m}) / (√a_m(ρ_b)·h_m(ρ_b)).
- **e-row:** Π₂z = Pz − Π₁z ≡ z − Π₁z. Subtracting ∇(χ̃₁h) gives
  Π₂z ≡ z + h∇χ̃₁ − ψ∇^⊥χ̃₁.
  The ramp piece is supported in [ρ_a, ρ_b] with |·|² = (h² + ψ²)χ̃₁′², so
  **e_out(m)² = (2/L)∫₀¹ s′(t)²(r^{2m} + r^{−2m}) dt / (a_m(ρ_b)h_m(ρ_b)²)**, a poly-exp closed form.

### 2.2 Certificates (zk260_arb.py, C², 120 bits)
Barta certificate for μ (the 249 identity generalised; brackets as in the header). Setup:
- interval [20, ρ_b], weight wr² = s′(t)²/L² on the ramp and 0 on [20, ρ_a];
- left bracket a_m(20)u − 20u′ ≥ 0 (I = 0);
- right bracket mu + ρ_bu′ ≥ 0;
- m = 0 clamped at 20.
- u is a C¹ Hermite interpolant on 600 cells; F > 0 and u > 0 are checked on arb balls with adaptive bisection.

| m | μ | b = μ^{−1/2} | c_out | **e_m ≤** | min F | brackets L / R |
|---|---|---|---|---|---|---|
| 0 | 0.177018 | 2.37679 | — | 3.37679 | 2.0e-4 | — / 0.090 |
| **1** | 0.141860 | 2.65503 | 1.36324 | **3.76450** | 1.13 | 1.0e-4 / 0.015 |
| 2 | 0.313107 | 1.78712 | 0.77719 | 2.79856 | 2.50 | 2.0e-4 / 0.047 |
| 3 | 0.510329 | 1.39983 | 0.50160 | 2.39983 | 4.07 | 3.0e-4 / 0.108 |
| 4 / 5 / 6 | 0.7299 / 0.9692 / 1.2266 | 1.1705 / 1.0158 / 0.9029 | 0.337 / 0.231 / 0.159 | 2.1705 / 2.0158 / 1.9029 | ≥ 5.8 | ≥ 4e-4 |
| ≥ 7 (PROVED) | ≥ (mL/s₁)² | ≤ 1.4645 | ≤ 0.13 | ≤ 2.4645 | | |

- Tail proof: ∫χ̃₂′²ψ²r = ∫s′²ψ²/(L²r) ≤ (s₁/(mL))²∫m²ψ²/r ≤ (s₁/(mL))²E. The e_m majorant is increasing in b and c, and both decrease in m.
- **e_z = sup_m e_m ≤ 3.7645 (m = 1), CLOSED.**

| m | 1 | 2 | 3 | 4 | 5 | 10 | 20 | 30 | ≥ 31 (PROVED) |
|---|---|---|---|---|---|---|---|---|---|
| c_ee (exact dist) | **12.04148** | 7.21120 | 4.59830 | 3.21061 | 2.36677 | 0.76022 | 0.16612 | 0.05501 | ≤ ρ_b/√(2m(m+1)) ≤ 0.779 |
| (no-dist ‖χ̃₁ψ‖) | 13.9054 | 7.2272 | 4.5986 | | | | | | |
| e_out | **3.60974** | 2.33472 | 1.74631 | 1.38753 | 1.14032 | 0.53994 | 0.18989 | 0.08681 | ≤ 1.1136, decreasing |

- Tail proofs:
  - c_ee: I_m(ρ_b) ≤ ρ_b²/(2m+2) and a_m ≥ m.
  - e_out: s′ ≤ s₁ and a_m ≥ m.
- m = 0: both constants are 0.
- **c_ee = 12.0415 and e_out = 3.6097 (m = 1), CLOSED.** Each is exact per mode (rank one), and both are dominated by the m = 1 harmonic interior: the field inside ρ_b is ∝ r − 1/r.

### 2.3 The slots
Let Λ(region) := Λ₀K^{−1/2}Y + Λ₀′T/K, with Λ₀/Λ₀′ taken as the regional max (Lemma W′):
- [20, 34.7]: 0.8837 / 0.9070;
- r ≥ ρ_b: 0.6507 / 0.5520. This is the [28.9, 100] cell max; [100, 200] gives 0.174 / 0.115; the street beyond 200 is **assumed** ≤ these values (S1).

| block | slot | bound |
|---|---|---|
| E_ce^tail (z_K·1_{r<ρ_b}) | c-row | c_z·Λ_in = 12.8852·Λ_in (249) |
| | e-row | θλ_𝒪·e_z·Λ_in = θλ_𝒪·3.7645·Λ_in (**new**) |
| E_ee^tail (z_K·1_{r≥ρ_b}) | c-row | c_ee·Λ_out = 12.0415·Λ_out (**new**; 241/249 never counted it) |
| | e-row, loc | θλ_𝒪(‖z_K‖_{[ρ_b,50]} + e_out‖z_K‖_{r≥ρ_b}) ≤ θλ_𝒪·4.6097·Λ_out (**new**) |
| | e-row, flux/Ω class on r ≳ 50 | **OPEN**, §2.4 |
| ring (tail) | e-row | θλ_𝒪·0.202013·‖ring‖_{Y_c} (C² coefficient, §1.1) |

Harmonic bookkeeping: z_K's output harmonics k′ ∈ [K−J, K) come from input k ≥ K. Y_e is ℓ² with weight (1+|k|) above K_E = 290 ≪ K, so (1+|k′|)/(1+|k|) ≤ 1 and Lemma W′'s ℓ²_k Schur bound carries over. This is the same convention as 241/249.

### 2.4 What is OPEN in E_ee^tail (structural)
- On r ≥ 50 (outside 𝒪), Y_e has no L² slot. z_K = (1−Q)∇·(Ũ⊗u₂ + u₂⊗Ũ), so the flux class requires
  n ≤ 2 sup W²|Ũ||u₂| ≤ 2 sup_{r≥45} W|Ũ| · N(u₂).
  Cutting with a smooth η on [45, 50] sends G·∇η to the loc slot.
- The Ω-class route (m_k = Pz_k/(ik)) needs sup W|Pz|/K. That is also a sup-level quantity.
- **G3 gives only ‖u₂‖ ≤ T/K and ‖∇u₂‖ ≤ K^{−1/2}Y (L²/H¹). A sup-level bound N(u₂) = sup W|u₂| for X_A on |k| ≥ K does not exist in the chain.**
- Candidate routes (none done):
  - (i) G3 at H² level (ν‖Δu₂‖ ≲ ΩT from the equation) plus 2-D Agmon, giving ‖u₂‖_∞ ≲ T√(Ω/(νK)), which decays like K^{−1/2}. It must be paired with sup_{r≥45} W Σ_{j≠0}|U_j|. That quantity is finite only if the street harmonics decay at least like W⁻¹ (not certified; the street beyond 200 is OPEN).
  - (ii) Give Y_e an L² (or Ḣ⁻¹) slot on the leakage band [K−J, K) for r ≥ 50. Then ‖∇·G‖_{Ḣ⁻¹} ≤ ‖G‖ ≤ 2Λ₀^{ext}T/K, which is K-decaying and trivial. This is a norm-design change to 105/83 and has to be checked against X's Y_e → X_e bound on that band (Theorem N is sup-based).
- **Status: OPEN.** Everything else in item 2 is CLOSED as a constant.

### 2.5 Note on 105's E_ce/E_ee split
105 (v55 §4) writes E_ce^tail ∋ z_K·1_{r<ρ_b} and E_ee^tail = z_K·1_{r≥ρ_a}. These overlap on the ramp, so the ramp would be counted twice.
- Under the stream partition, the output split is Π₁/Π₂ of the **whole** z_K, not an indicator split.
- The disjoint split at ρ_b used here is exact (linearity) and is what the constants above bound.
- Recommend that 105's "1_{r≥ρ_a}" read "1_{r≥ρ_b}". Not edited here, per the rules.

## 3. Item 3: exterior K* with all C² constants (sweep260.py; case A, Ω = 0.4355, pol_k16, float/IND)
x = c₁·ring + c_z Λ_in + c_ee Λ_out. Δw_ee^tail/λ_𝒪 = 0.202013·ring + 3.7645 Λ_in + 4.6097 Λ_out (loc slots only).

| K | 120 | 7680 | 1.23·10⁵ | 10⁶ | 10⁷ | 10⁸ |
|---|---|---|---|---|---|---|
| ring (C², c₁ = 1.346475) | 179.4 | 10.48 | 4.296 | 2.438 | 1.349 | 0.755 |
| c_z term | 23.9 | 1.21 | 0.286 | 0.099 | 0.031 | 0.0098 |
| c_ee term (new) | 16.3 | 0.833 | 0.197 | 0.068 | 0.021 | 0.0068 |
| x | 219.6 | 12.52 | 4.779 | 2.605 | 1.402 | 0.771 |
| core ‖E_c‖ W2 (C²) | 81.74 | 4.935 | 2.022 | 1.147 | 0.635 | 0.355 |
| x·y (W2) | 1.80e4 | 61.8 | 9.66 | 2.99 | 0.890 | 0.274 |
| Δw_ee^tail / λ_𝒪 | 40.1 | 2.24 | 0.803 | 0.421 | 0.220 | 0.119 |

| variant | x·y ≤ 2.5: W2 / W0 | x·y ≤ 2.0: W2 / W0 |
|---|---|---|
| 249 reproduced (C¹ ring, c₁ 1.3424, c_z) | 7.863·10⁵ / 1.219·10⁶ | 1.194·10⁶ / 1.861·10⁶ |
| C² ext ring + C² c₁, core C¹ | 1.034·10⁶ / 1.610·10⁶ | 1.575·10⁶ / 2.467·10⁶ |
| C² ext + core, no c_ee | 1.331·10⁶ / 2.080·10⁶ | 2.033·10⁶ / 3.192·10⁶ |
| C² everywhere + c_ee (0F, superseded v67) | 1.394·10⁶ / 2.170·10⁶ | 2.121·10⁶ / 3.318·10⁶ |
| **C² everywhere + c_ee, DTN c₁ (adopted v67, 309)** | **1.5175·10⁶ / 2.3658·10⁶** | **2.3118·10⁶ / 3.6203·10⁶** |
| C¹ everywhere + c_ee (comparison; zk constants at C²) | 8.341·10⁵ / 1.287·10⁶ | 1.260·10⁶ / 1.956·10⁶ |

- x·y is monotone decreasing on [K*, 10¹⁰] (200 points) in every row.
- **Cost of the C² cut plus c_ee: ×1.77 in K*, almost all through C_χ.** Of this, ×1.31 comes from the ext ring and ×1.29 from the core C_χ. The new c_ee term adds a further ×1.05.
- **Δw_ee^tail at K* (loc slots): 0.382 λ_𝒪 (W2) / 0.336 λ_𝒪 (W0)**, i.e. 0.153 / 0.135 at λ_𝒪 = 0.4.
  - It enters the e-row condition (1 − w_ee − Δw_ee − Z₁^e), at the same place as 230's 0.185λ_𝒪 term, which it now contains.
  - The r ≥ 50 flux part is not included (OPEN, §2.4).
- D-interval (v56): none of the constants in §1–§2 involves D. The sweep coefficients are orbit sups (pol_k16), so D enters only through the orbit/far-wake constants (S1–S3), which are unchanged here.

## 4. What remains
- E_ee^tail flux/Ω-class slot on r ≥ 50: **OPEN**. It needs a sup-level tail bound N(u₂), or the norm change (ii) of §2.4.
- Λ₀/Λ₀′ ([20, 34.7] and r ≥ ρ_b) for the production orbit: **POD** (`cd scripts; GAL_R=200 OMP_NUM_THREADS=1 ORBIT=<R200.npz> python3 usup209.py 20 34.7` and `… 34.7 200`). The street beyond 200 is S1 (OPEN).
- Lemma P at a C² test profile: optional (§1.2).
- zk260 at CUT = 3 was not rerun: it exceeded the 2-minute slot, and C¹ is not the convention.
- 105 bookkeeping 1_{r≥ρ_a} → 1_{r≥ρ_b} (§2.5): **not edited** (rules).
- Low band |k| < K: items 9/11 are OPEN on 120 ≤ K < 2.17·10⁶ (W0), a wider band than before.

## 5. Status summary
- C² constants:
  - c₁ = **1.34647429487** (arb, 0F; v67 DTN: **1.41259776637**), ‖Π₂‖ **1.5020171** (DTN 1.6028693), e-row **0.202013 λ_𝒪** (DTN 0.194099), c_z **12.8852**, C_χ **4.79775** (ext) / **1.36497** (core), and the ring sups: **CLOSED**.
  - Lemma P: unchanged (not a frozen-ring cut).
- z_K slots:
  - e-row of E_ce^tail: e_z = **3.7645**, **CLOSED**.
  - c-row of E_ee^tail: c_ee = **12.0415**, **CLOSED** (a new term, previously uncounted).
  - E_ee^tail loc slot: 1 + e_out = **4.6097**, **CLOSED**.
  - E_ee^tail flux slot (r ≥ 50): **OPEN**.
- Exterior K* (x·y ≤ 2.5): **v67 DTN 1.5175·10⁶ (W2) / 2.3658·10⁶ (W0)** (309; 0F was 1.394·10⁶ / 2.170·10⁶), **REDUCED**. It is a float sweep and depends on pol_k16 Λ/core, S1–S3, and the OPEN flux slot. Δw_ee^tail at K* is ≤ 0.38 λ_𝒪 (loc part).

## Referee 257/258/259/260
(Hostile referee, round v56. Reruns: `ux257.py`; `c1_260_arb.py 30`, `cchi260_arb.py`, `sweep260.py 0.4355` (CUT=5); `bound258.py B|D 120`; and a combined bound (scratchpad/bound_ref258x259.py = bound258 with 259's k259 cover in ZARB NU). All reproduce the printed digits unless stated.)

**257**
- R1 (gap, C_g). §1.2 absorption assumes M = sup e^{βd}|∇k| < ∞ a priori. "True for the smooth solution with Lemma T decay" is not proved: Lemma T is a bound on k, not on ∇k. The fix is standard: run the same representation with a truncated weight min(e^{βd}, N) (or β−ε), where M_N is finite by interior regularity, and let N → ∞. Nothing in the doc does this. **C_g stays REDUCED (M < ∞ lemma missing) + IND**, not "CLOSED as a lemma". The same applies to G_V (Lemma V′).
- R2 (τ). §1.3 gives T only for τ ≤ 1. On U near θ = π, ∂ₓd = −2, so τ = 2. If C_g is used on all of r ≥ R₀ and not only on 237's backward-wake regime, the τ = 2 row is needed. That row exists in opt_13_1_2_0.09.log: T = 457 at δ̄ = 0.2 (C_g-eq 12.9, **above 237's ≤ 10 budget**), and 386.7 at δ̄ = 0.167. The doc must state that the C_g application region has τ ≤ 1.
- R3. δ̄ in the absorption includes a_U (OPEN), so T is conditional on a_U + sup|w_A| ≤ 0.033.
- R4 (inf Ū_x). Reproduced: 0.112925·D, and 1 − sup = 0.8340002 at D = 1.47. Nit: the allowed a_U at u_* = 0.834 is **+2.3e-7**, not −2e-7. The conclusion stands anyway: u_* = 0.834 is dead at D = 1.47, and u_* = 0.80 is the right choice. The Oseenlet part is CLOSED. The x ≥ R₀ claim is argued by r^{−½} monotonicity plus the r ≤ 1000 grid; acceptable.
- R5 (250 rewrite). Re-derived: L e^{−β′d} = β′e^{−β′d}[(1−2νβ′)t − w·∇d + ν/r], |∇d|² = 2t, Δd = 1/r. With the worst sign of w₁, minimising over t gives exactly r w₂² ≤ 2ν(a − |w₁|). The numbers check (8 → a = 0.5077; 7.2e-4 = 0.38²/200). The retraction is correct. The obstruction (the trace at θ = π) is correctly identified. §0 row 5 of 250 is still not edited, so there is an internal inconsistency until it is.

**258**
- Reproduced: bound258 B 120 → 1.8970 (×1.031); D → 4.0414. The precision ladder is sound in principle, because every accepted value is the upper endpoint of a finite ball. y_S point 0.27718 and cover 0.2819: accepted, **CLOSED at the grid + Lemma K under k244 H1–H4**. m ≥ 1 y_S at CUT = 5 is not run (IND, non-binding).

**Consistent band (258 y_S CUT = 5 + 245 m ≥ 1 cells + 259 N_U cover)**. This combination replaces both 258's and 259's band tables.
| K | 120 | 129 | 130 | 135 | 136 | 137 | 138 | 140 | 145 |
|---|---|---|---|---|---|---|---|---|---|
| B x·y | **1.544** | | 1.136 | 0.990 | 0.965 | 0.940 | | 0.869 | 0.771 |
| D x·y | **3.429** | 2.544 | **2.467** | 2.129 | 2.070 | 2.013 | **1.959** | 1.852 | 1.628 |
- B: margin **×1.157 (2.0) / ×1.310 (2.5)**. 259's 1.512 / ×1.170 used the CUT = 3 y_S and is superseded. **REDUCED** (pol_k16 stand-in, x_S, FARG/FARU, T/K float).
- D: ≤ 2.0 from **K = 138**, ≤ 2.5 from **K = 130**. **OPEN on [120, 137]**. The D m = 0 values are still 233-heuristic scaled.
- Binding: in B at K = 120 the ext N_U^ = 6.4859 is **set by the m ≥ 1 cell (6.486)**, not by m = 0 (6.4832). Any further m = 0 N_U work buys nothing in B until ext m ≥ 1 is tightened. This confirms 259 §4's heuristic, now on 245's cells.

**259**
- Lemma 259.1: re-derived. Cov(A(η)) = δ/L + 2L min(τ, τ′) + 1 a.e. (cross term 1_{τ<τ′} + 1_{τ′<τ}). diag(w²) ≤ μ² gives the PSD bound. The independence of the in-part and the S-part rests on the disjoint white-noise supports, which is fine. **PROVED.**
- Lemma 259.3: the "degree ≤ 5" claim for ph′ and 2ph + τph′ is taken from the code, not re-checked.
- Lemma 259.2: the dominant piece is 2μ sup|ph|/L (continuous spectrum). Correct, and honestly flagged.
- Ext 6.4567 / cover 6.4832: accepted as **CLOSED under H1–H4**. E_U = 1.85 is still added in full.
- The λψ cancellation (§3) is **IND only**. The sign bookkeeping is admitted unverified, and "drop the white part → 4.179" is not a bound. Its payoff is capped (B 1.456, D at K ≈ 135 per 259's own estimate) because ext m ≥ 1 binds. Low priority.
- The "ext m ≥ 1 N_U binding" item is now confirmed on 245's cells (see above) and is no longer merely a heuristic.

**260**
- Reproduced: c₁ = [1.34647429487 ± 3.1e-12], ‖Π₂‖ 1.502017, C_χ 4.79775 / 1.36497, and the sweep K* 1.3942e6 / 2.1702e6 (and 2.12e6 / 3.32e6 at 2.0). Rows match.
- Checked e₁: σ* = b/(c² − 1) = 0.579 gives e₁² = 14.17, e₁ = 3.764 ✓.
- c_ee = 12.04 being uncounted in 249 is a **genuine undercount** of 249's K*. It costs ×1.05.
- ρ_b split: correct. The split is exact by linearity, and 105's 1_{r<ρ_b} / 1_{r≥ρ_a} double-counts the ramp. **The 105 edit IS needed**, but it is a choice, not uniqueness: a ρ_a split is also legitimate (with no rank-one c_ee, and an e-row on the inner piece). ρ_b is fine because its constants are now certified.
- **Blocking:** the E_ee^tail flux/Ω slot on r ≥ 50 is OPEN (there is no sup-level N(u₂) in the chain). Every K* is conditional on it. Of the two routes, (ii) (an L² slot on the leakage band) is the cheaper one, but it touches Theorem N. The street beyond 200 (S1) is still an assumption.
- Minor: sweep260's Δw includes the 4.6097 loc slot in all variants, including "no c_ee". This is harmless, but the table label should say so.
- Status: the constants are **CLOSED**. K* is **REDUCED + OPEN (flux slot)**. The low band is 120 ≤ K < 2.17e6 (W0).
