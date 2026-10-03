# 259 — tight m = 0 0F N_U (C² cut): joint Galerkin of the whole Φ̃-covariance, replacing 226 §2.4's S-local estimate

Inputs: 226 (Lemma 226, §1(iv) N_U form, §2.4 crude S-local), 244 (arb244 CUT = 5, k244 cover, bound244), 245/Referee 244–246, 239 (H1–H4).
Convention: C² smootherstep cut, same supports (core (1, 100), S = [37, 50]; ext walled (1, 1000), S = [20, 24]). ν = 2/65, Ω_lo = 0.4355, pol_k16 weights,
FARG/FARU far stand-ins in the E/Δ terms only (as 226/244). Group-A D does not enter any quantity here.
New scripts (`scripts/`): `arb259.py` (rigorous point values), `k259.py` (k-uniform cover on top of k244), `bound259.py` (bound244 with the new N_U), `pod259.sh`.
Data: scratchpad/d259/{ext_pts,core_pts}.txt, fdsplit.py, fchk.py (float checks).
Run (OMP_NUM_THREADS=1):
- `LAY=ext|core CUT=5 NB=100 ND=100 python3 arb259.py 120 140 160 240 960 7680 30720 123000 497000` (3–15 s per k)
- `LAY=ext CUT=5 NB=100 ND=100 python3 k259.py 2.5939` / `LAY=core … k259.py 2.5967` (≈ 60 s each)
- `ARB=1 CERT=1 python3 bound259.py B|D 120 125 … 160`

## 0. Verdict
| item | status |
|---|---|
| Lemma 259.1: exact Φ̃-covariance of the N_U data (in-part + S-part) is ≤_PSD (c_U + μ²)·1⊗1 + 2μ²L·min(τ,τ′) + (μ²/L)·δ, μ = U_S/r₁ | **PROVED** (§1) |
| Lemma 259.2 (white-noise Legendre tail) and 259.3 (tail/Galerkin cross term only through the top ≈ 17 modes) | **PROVED** (§1) |
| Tight N_U, m = 0 0F, CUT = 5, at k = 120, 140, 160, 240, 960, 7680, 30720, 1.23e5, 4.97e5 (+ k → ∞ limit) | **CLOSED (rigorous)** at those points. **Ext 9.575 → 6.457**, core 3.943 → 3.687 at k = 120 (§2). k = 1500 hit the 298 s timeout (Bessel escalation, as in 244): **POD** |
| k-uniform cover sup_{k≥K′} N_U (k244 Bcover + the new joint T₀) | **CLOSED (rigorous) under 239's H1–H4**, as in 244: **ext 6.4832, core 3.9097** at K′ = 120 (were 9.7361 / 4.1502) |
| Target "near FD 4.22 (ext)" | **NOT reached.** The Φ̃ part is now 4.609 (Gal 4.603; FD's *total* is 4.222). The remaining excess is the F₁ energy term E_U = 1.848, which is additive and O(1) (§3). **OPEN** lever (§3) |
| Band, model B (pol_k16) | x·y(120) **1.858 → 1.512**, margin on remainder constants ×1.043 → **×1.170** (2.0) / ×1.323 (2.5). Still **REDUCED**: y_S is a CUT = 3 input, and pol m ≥ 1 is heuristic (244 §4) |
| Band, model D (R200, 233-heuristic m = 0 scaling) | x·y(120) **3.985 → 3.380**. ≤ 2.0 from **K = 137** (was 143), ≤ 2.5 from K = 130 (was 135). **OPEN for K ∈ [120, 136]** |
| New binding term | ext m ≥ 1 N_U (B: 6.42, D: 6.89, both heuristic/partial-grid) is now **≈ equal** to ext m = 0 (6.48). Further m = 0 tightening alone buys little (§4) |

## 1. Lemmas
**Lemma 259.1 (covariance).** By 226 §1(iv), for r ∈ S: Φ̃(r) = ℓ(Ξ_in) − U(r)Ξ₁(r) + ∫_{r₁}^r U(Ξ₂ − Ξ₁)/s ds (+ the ŷ-terms, bounded by TUtiny ≤ 1e-236).
Put ηᵢ = s√L·Ξᵢ, white in L²(dτ) (‖Ξ‖²_{s ds} = ‖η‖²_{dτ}), and w = U/s ≤ μ := U_S/r₁ on S. Then
  Φ̃_S = A(wη),  A(ζ₁, ζ₂) = −ζ₁/√L + √L∫₀^τ(ζ₂ − ζ₁).
So T_S T_S* = 𝒱 A diag(w²) A* 𝒱* ≤ μ² 𝒱 AA* 𝒱*. AA* is exact: the kernel of (a, b) = (ζ₁, ζ₂ − ζ₁) is [[1, −1], [−1, 2]]δ, giving
  AA* = δ/L + 2L·min(τ, τ′) + [1_{τ<τ′} + 1_{τ′<τ}] = **δ/L + 2L·min + 1**.
The in-part is c_U·1⊗1 (226) on independent data. Total covariance ≤ (c_U + μ²) + 2μ²L·min + (μ²/L)δ. This is realised by three **independent** processes: a constant, a Brownian (β = 2μ²), and white noise.
So TT* = the Gram of the stacked output polynomials. The Brownian part uses q = qpoly(∫P_{j−1}) as in arb226; the white part uses q = qpoly(P_j) with scale μ²(2j+1)/L.
226 §2.4 instead bounded the S-part separately (TUS + TUB, in quadrature with TUin, via triangle and HS bounds). The joint Gram removes both losses: FD shows the in- and S-parts are **not** additive (ext FD: in 4.10, S 4.14, joint 4.22). ∎

**Lemma 259.2 (white tail).** For b ⊥ P_{<ND} in L²(dτ), with G = ∫₀^τ b and ‖G‖ ≤ ε‖b‖, ε = 1/(2ND − 1) (226 bound):
  q_b = 2ph·b − ph′G − ∫_τ¹ ph″G and q_b(0) = −∫ph″G.
Hence ‖T_⊥‖ ≤ tD = (μ/√L)·√(σ₀‖ph″‖²ε² + L(2 sup|ph| + (sup|ph′| + ‖ph″‖)ε)²)/L.
At ND = 100: tD = 1.419 (ext) / 0.427 (core). This is essentially the multiplier 2μ sup|ph|/L = 1.343, which has continuous spectrum and does not shrink with ND. ∎

**Lemma 259.3 (cross term).** For ND ≥ 8, b ⊥ P_{<ND} kills q_b(0) and ∫q_b, since ph′ and 2ph + τph′ have degree ≤ 5. So the output pairing is L²(dτ), and
  ⟨T_G a, T_⊥ b⟩ = (μ/L^{3/2})⟨Π_{≥ND}(2ph·q_a + ph′∫₀^τ q_a), b⟩.
Only Galerkin modes whose w-polynomial reaches degree ≥ ND contribute (17 rows at NB = ND = 100). With c² ≤ (μ²/L³)‖H‖_F (exact fmpq projections):
  ‖T‖² ≤ λ_max[[λ_G, c], [c, tD²]], and ‖T₀‖ ≤ that^{1/2} + tB, where tB = TAILC·√(2μ²)/(2NB − 1) (triangle for the Brownian tail).
c = 0.584 (ext) / 0.053 (core). The quadrature version would give 4.81 instead of 4.609 (ext). ∎

**Monotonicity (for the cover).** λ_G is PSD-monotone in c_U (constant-mode variance). The cross term c does not involve the constant mode (degree 8 < ND). So T₀(c_U) is nondecreasing.
k259 certifies T₀ once at c_ref ≥ max over cover cells of c_U. It uses Weyl, λ_G(c) ≤ λ_G(c_ref) + (c − c_ref)₊V₁², only if a cell exceeds c_ref; this never happened.
TUtiny and E_U are taken from the k244 Olver constants at the cell's x_a (both are nonincreasing in x).

**Checks.**
- Float discretisation of the same model (fchk.py, 3000 cells, white noise included exactly): λ^{1/2} = **4.6033**, against arb Gal 4.60341 ✓.
- Gal is converged at NB = ND = 20 (4.60341 at 20, 40, 60 and 100).
- LDLᵀ certificate passes at the first margin (1e-9, 200 bits) everywhere.

## 2. Results (CUT = 5, NB = ND = 100; "≤" is rigorous)
**Ext** (μ = 0.06528, U_S = 1.3056, U_f = 1.3895 stand-in)
| k | 120 | 140 | 160 | 240 | 960 | 7680 | 30720 | 1.23e5 | 4.97e5 | ∞ (limit) |
|---|---|---|---|---|---|---|---|---|---|---|
| **N_U ≤ (259)** | **6.4567** | 6.4175 | 6.3860 | 6.3025 | 6.1171 | 5.9973 | 5.9646 | 5.9482 | 5.9400 | 5.9319 |
| N_U ≤ (244) | 9.5748 | 9.5128 | 9.4619 | 9.3226 | 8.9930 | 8.7147 | 8.6205 | 8.5726 | 8.5493 | |
| T₀ (Φ̃ part) ≤ | 4.6090 | 4.6086 | 4.6083 | 4.6077 | 4.6069 | 4.6066 | 4.6065 | 4.6064 | 4.6064 | 4.6064 |
| E_U (F₁) ≤ | 1.8477 | 1.8090 | 1.7777 | 1.6947 | 1.5101 | 1.3908 | 1.3581 | 1.3418 | 1.3336 | 1.3255 (= 2C_A U_f) |
| c_U | 2.2662 | 2.2196 | 2.1803 | 2.0681 | 1.7832 | 1.4773 | 1.3604 | 1.3010 | 1.2727 | ≤ 1.2869 (C_free,L) |

FD (midk244, hx 1e-3, k = 120): **4.2223** total. Ext loss ×2.27 → **×1.53**.

**Core** (μ = 0.03252)
| k | 120 | 140 | 160 | 240 | 960 | 7680 | 30720 | 1.23e5 | 4.97e5 | ∞ |
|---|---|---|---|---|---|---|---|---|---|---|
| **N_U ≤ (259)** | **3.6874** | 3.6507 | 3.6196 | 3.5300 | 3.2950 | 3.0304 | 2.9240 | 2.8682 | 2.8411 | 2.8536* |
| N_U ≤ (244) | 3.9434 | 3.9091 | 3.8802 | 3.7970 | 3.5805 | 3.3408 | 3.2457 | 3.1962 | 3.1722 | |
| T₀ ≤ / E_U | 3.2262 / 0.4611 | | | | 2.8672 / 0.4278 | | | | 2.4307 / 0.4104 | |

FD core k = 120: 3.1628, so the loss drops from ×1.25 to **×1.17**. (*The ∞ column uses C_free,L, which is slightly above the pointwise c_U(4.97e5).)

**k-uniform cover** (k259; sup over k ≥ K′)
| K′ | 120 | 125 | 130 | 135 | 140 | 145 | 150 | 160 | 200 | 1000 | 10⁴ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ext | **6.4832** | 6.4729 | 6.4628 | 6.4554 | 6.4456 | 6.4361 | 6.4290 | 6.4153 | 6.3661 | 6.1419 | 6.0183 |
| core | **3.9097** | 3.9087 | 3.9077 | 3.9070 | 3.9060 | 3.9051 | 3.9044 | 3.9030 | 3.8981 | 3.8760 | 3.8638 |
| 244 ext / core | 9.7361 / 4.1502 | | | | 9.6606 / 4.0985 | | | 9.6000 / 4.0570 | 9.4988 / 3.9852 | | |

Notes on the cover:
- The core cover is certified at c_ref = max cell c_U (2.5967). Core T₀ is sensitive to c_U (3.447 at c_ref vs 3.226 at the pointwise c_U(120) = 2.269), so the core cover is +6 % over the grid point. This is the same looseness as k244's Bcover; not improved here.
- Ext T₀ is flat in c_U (the top vector is S-dominated).

## 3. Why FD 4.2 is not reached (ext): the F₁ multiplier cancellation — OPEN
The bound is N_U ≤ ‖F₀[Φ̃]‖ + E_U, with E_U = U_f(2C_A + ν(…)/√(2ν|λ|)). The 2C_A·U_f = 1.326 piece is the energy bound on 2νχ′u′.
For rough S-data (scale ≪ 1/x), νu′ ≈ −UΞ₁ carries the rough part. So F₁'s 2νχ′u′ term and F₀'s multiplier 2pΦ̃ (≡ 2χ′Φ̃, the non-compact tD ≈ 1.34) are the **same object** (2χ′λψ-type), and they largely cancel in the true operator.
Evidence (IND):
- ‖F₀[Φ̃]‖ = 4.603 > FD total 4.222, so F₁ reduces the norm.
- Dropping the white part entirely gives 4.179 (fchk.py), which is just below FD.

A rigorous route is to rewrite F in the variable Ψ = λψ. By 226(i), Ψ = Φ̃ + ν(u′ + u/r): the 2χ′-multiplier then acts on Ψ, whose covariance is the δ smoothed at scale 1/x (the ring-local Green function h_r = λ̄R*(1_{s<r}/s)). The F₁ remainder then has only u, ψ terms, which are O(ν‖u‖) small.
- Needed: the sign bookkeeping of 216 §3/226(ii) for the 2νχ′u′ term (**not verified here**; my own reconstruction could not fix it), plus a PSD bound for Cov(Ψ) on S from the closed-form h_r.
- Expected gain: E_U 1.85 → ≈ 0.4, so ext N_U ≈ 4.8–5.0.

**Ceiling of this lever (IND):** with ext 4.64 and core 3.45 (i.e. E_U removed), B goes 1.512 → 1.456 and D goes 3.380 → 3.250 (2.0 at K ≈ 135). The gain is small because of §4.

## 4. Band (bound259 = bound244 with the §2 cover; everything else is 244's inputs)
| K | 120 | 125 | 130 | 135 | 137 | 140 | 145 | 150 | 155 | 160 |
|---|---|---|---|---|---|---|---|---|---|---|
| **B** x·y (259) | **1.512** | 1.287 | 1.109 | 0.966 | | 0.847 | 0.750 | 0.669 | 0.601 | 0.542 |
| B (244) | 1.858 | 1.582 | 1.363 | 1.187 | | 1.035 | 0.917 | 0.818 | 0.734 | 0.659 |
| **D** x·y (259) | **3.380** | 2.846 | 2.427 | 2.093 | **1.978** | 1.818 | 1.597 | 1.413 | 1.260 | 1.127 |
| D (244) | 3.985 | 3.355 | 2.861 | 2.467 | | 2.134 | 1.874 | 1.659 | 1.478 | 1.318 |

- B at K = 120 uses: core N_U^ 3.910, N_g 6.734; ext N_U^ 6.483, N_g 8.900. y ≤ 1.160, x ≤ 1.303. Margins: ×1.170 (2.0), ×1.323 (2.5).
- D crosses 2.0 at K = 137 (136: 2.034, 137: 1.978) and 2.5 between 129 (2.503) and 130 (2.427).
- **Binding structure has changed.**
  - Ext m ≥ 1 N_U (the "max m ≥ 1" column: B 6.423, D 6.893 at K = 120) now equals or exceeds the m = 0 value, so the ext N_U^ = max(…) is set by m ≥ 1 in D (7.17 = scaled m = 0) and almost in B.
  - In D the dominant constants remain N_g (core 12.09, ext 14.67), which are 233-heuristic scaled.
  - So the next levers are: (a) ext m ≥ 1 N_U certified/tightened (245 V_U, ext Riccati Q, POD 244); (b) the certified D per-cell file through arb244/k244 (N_g); (c) y_S at CUT = 5.
- Inputs not certified here are unchanged from 244 §4: y_S (CUT = 3), pol m ≥ 1 (ratio heuristic), D's m = 0 scaling (233), x_S, the far stand-ins, the T/K float bisection, and the s2_k16/R200 weights.

## 5. POD
```
cd /root/cyl/prod/final_proof/scripts
P=120 bash pod259.sh          # arb259 on the 838-point grid, core + ext (incl. k in [1e3, 2e3]; ~5 min per job there)
```
Pass criteria:
- 838 lines per layout, no Traceback;
- grid max N_U ≤ the k259 cover (core 3.9097, ext 6.4832);
- N_U nonincreasing on the grid (observed at the 9 points).

For model D, rerun `k259.py` with `GSJ/USJ` = the D per-cell files once they exist, then put the values into bound259's ZARB instead of the 233 scaling.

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
