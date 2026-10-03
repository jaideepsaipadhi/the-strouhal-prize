# 298 — Item 3 closed: the Ω-class at H¹ (no √k, no far-field bound)

Inputs: 297 (+ Referee v64), 290, 105 (post-v64), 12 §2–§5.1 (Ω-class, Lemma M).
Script: `scripts/a298/omega_h1.py` → `omega_h1.log` (python-flint arb, 80 bits, ≈ 1 s).
Edited: 105 only (v65 amendment, §2 Y_e/X_e, §7 REG-𝒪 row). Backup: `105_PARAMETRIX.md.bak_v65`.

## 0. Verdict
| item | status |
|---|---|
| Ω-class H¹ bound | **PROVED (arb), k-uniform**: θ_𝒪μ_Ω/λ_Ω = 1.3134e4 = **5.275 M₀**, with μ_Ω ≤ 171.43 |
| Price | A norm change, route (a) + global slot. (b) alone does not suffice (§1). The Ω-class cost gains λ_Ω‖∇m‖_{L²(R²)}. The X_e gradient slot becomes global at k ≠ 0 |
| Far-field kernel bound (route (c)) | **Not needed.** The slot is global and Plancherel is exact |
| Residual inputs | ‖∇ū_k‖_{L²(r≥ρ₀)}, k ≠ 0, from x̄. These sit with Y-ext (already OPEN, decisive). There is also a new L-entry for the Ω monomial (§3), with a formula but not yet evaluated |
| Item 3 overall | **CLOSED (structure + constants)**, modulo x̄ inputs that were already on the Y-ext list |

## 1. Where Ω-class data arise (route (a))
12 §3 lists two sources, and 105 adds no third.
1. **The Ω column** c = ik ū. In 105 it never meets ‖A‖. It enters only through ζ = X((1−χ₁)c), the explicit rank-one corrector (Lemma 105-E step 4). Here m = (1−χ₁)ū_k is an orbit field.
2. **The Ω monomial ik δΩ v**, the δΩ × velocity part of B = D²F. Here m = δΩ·v and v = velocity of Ay, which is *arbitrary* in X.
3. **The ikΩ̄v̄ part of F(x̄)**, which is a Y₀ term only.

E creates no Ω-class data: B_w u is flux class, and the commutators and p∇χ are loc class.

**Why (b) alone fails.** Moving the column into the Ω component (it is rank one, and 105 already does this via ζ) disposes of source 1 only. Source 2 is not finite-dimensional, and it feeds Z₂ = L‖A‖², so ‖A‖ must be bounded on it. The √k must therefore be removed at the level of the norm.

## 2. Lemma 298-1 [PROVED]
**Statement.** Let k ≠ 0 and m ∈ Ḣ¹(R²), with m zero-extended and divergence not required. Then

  ‖∇X(ik m)‖_{L²(R²)} ≤ μ(k)‖∇m‖_{L²(R²)},  μ(k) := |k| / min_ξ|m_k(ξ)|,  m_k = i(|k|Ω̄ + ξ₁) + ν|ξ|².

**Proof.**
1. The symbol of ∇X(ik·) is ξ ⊗ P(ξ)·ik/m_k(ξ), with |P| ≤ 1.
2. So its pointwise size is ≤ (|k|/|m_k|)·|ξ||m̂|. Apply Plancherel. ∎

**Why this removes √k.** 297 charged m in L², which gives the symbol |k||ξ|/|m_k|. That symbol peaks at |ξ| ~ √(k/ν), and the peak is the √k. Charging m in Ḣ¹ moves the |ξ| onto the data, and |k|/|m_k| is bounded because the ik cancels against the time part of m_k.

**The minimum of |m_k|.** Since ν²|ξ|⁴ ≥ ν²ξ₁⁴, setting y = a + ξ₁ (a = |k|Ω̄) gives

  min|m_k|² = min_y [y² + ν²(a − y)⁴].

- The minimiser has 0 ≤ y < a:
  - for y ≥ a, the value is ≥ y² ≥ a², while g(a − ε) = a² − 2aε + ν²ε⁴ < a² for small ε;
  - for y < 0, g(y) > g(−y).
- On [0, a), (a − y)⁴ increases with a.
- Hence min|m_k| is non-decreasing in a.
- Consequences: μ is maximal at Ω̄ = Ω_lo = 0.4355, and μ(k) ≤ k/min|m_1|-type bounds decrease.

Crude tail bound for k ≥ 21: min|m| ≥ min(νa²/4, a/2), which gives μ(k) ≤ max(4/(νΩ²k), 2/Ω) ≤ 32.64.

**Arb results** (`omega_h1.log`; branch-and-bound on y; k = 1..20 at both ends of I_Ω, plus the tail bound):

| k | 1 | 2 | 3 | 5 | 10 | 20 | ≥ 21 |
|---|---|---|---|---|---|---|---|
| μ(k), Ω_lo | **171.43** | 85.81 | 57.31 | 34.58 | 17.72 | 9.61 | ≤ 32.64 |

So min|m_k| ≈ νa² and μ(k) ≈ 1/(νΩ²|k|).

**Slot constant.** μ_Ω ≤ 171.43, so θ_𝒪μ_Ω/λ_Ω = **1.3134e4 = 5.275 M₀** at λ_Ω = 0.4. If the e-row is balanced, a larger λ_Ω moves this constant into L instead.

## 3. Norm changes (adopted in 105 v65) and consumers
**The two norm changes.**
- **Y_e, Ω-class cost:** n_Ω(m) = sup W|m| (12, unchanged, for Lemma M's sup part) + λ_Ω‖∇m‖_{L²(R²)}.
- **X_e gradient slot:** global ‖∇·‖_{L²(R²)} at k ≠ 0, and local ‖∇·‖_{L²(𝒪)} at k = 0. There is no Ω-class at k = 0, and the k = 0 loc bound is only local (297 Referee: 5.771 M₀).

**v64 constants, re-checked for the global slot.**
- loc k ≥ 1: s₁ is a whole-plane symbol sup, so the constant is unchanged at 2.298 M₀.
- flux: ‖∇X∇·G‖_{L²(R²)} ≤ ‖G‖_{L²}/ν, with ‖G‖_{L²(r≥20)} ≤ 0.99059 n(G). That is already global, so 0.3963 M₀ is unchanged.

**Consumers.**
- **Source 2, the B monomial.** Its Π₂ part is ik δΩ·𝒞_{χ̃₂}v. Its new cost is λ_Ω|δΩ|‖∇𝒞_{χ̃₂}v‖_{L²}, which is at most λ_Ω|δΩ| times the sum of:
  - the global e-slot (/θ_𝒪θ_X);
  - X_c's H¹ on [ρ₀, ρ_c];
  - ring terms M_χ(sup|v| + ρ⁻¹‖ψ‖) on S̃₂;
  - |δΩ|‖∇ζ‖.

  This is a **new L-entry, with no k factor**: it is ℓ¹-weight compatible, with (1+|k|) on both sides. The formula is given here; the number is not evaluated (it needs θ, θ_X and the Π-cut constant c_χ).
- **Sources 1 and 3.** These need ‖∇ū_k‖_{L²(r≥ρ₀)} (k ≠ 0) and ‖∇((1−χ₁)ū_k)‖ from x̄. They are part of Y-ext / EXT-XBAR, which is OPEN, decisive, and not new.
- **Consumers of the slot** (commutators, L_𝒪) read ∇ only on 𝒪 ⊂ R², so global ≥ local and nothing worsens.

## 4. Honest status
- **PROVED (arb).** The Ω-class H¹ bound is k-uniform: μ_Ω ≤ 171.43 and the slot constant is 5.275 M₀. No far-field kernel bound is needed.
- **Definition change (adopted in 105 v65).** The Ω-class gets an Ḣ¹ cost, and the X_e slot is global at k ≠ 0.
- **Not done.**
  - The numerical value of the new L-entry, which feeds Z₂ and is ≤ 5.3 M₀-type.
  - Re-certifying Y₀^e in the new Ω-class norm. Its Ω-class component needs ‖∇v̄_k‖_{L²} on r ≥ ρ₀, which is inside Y-ext.
- **Caveat.** Lemma M (12) and Lemma 298-1 define X(ik m) on overlapping classes (sup W|m| div-free and Ḣ¹). They agree on the intersection by uniqueness in X_ext (12 Theorem N). That uniqueness is stated in 12 and not re-proved here.

## Referee
**Verdict: ACCEPTED_WITH_NOTES.**
- **Lemma 298-1 is correct.** The symbol bound |ik||ξ||P|/|m_k| ≤ (|k|/|m_k|)|ξ| plus Plancherel is valid for whole-plane, zero-extended m ∈ Ḣ¹. The reduction to ξ₂ = 0 and to y ∈ [0, a) is correct, and so is monotonicity in a (hence in Ω, so checking at Ω_lo suffices). For k < 0, |m_k(ξ)| = |m_{|k|}(−ξ)|.
- **omega_h1.py was rerun and reproduces the stated values:** μ(1) = 171.42877 at Ω_lo, and the slot constant is 1.3134e4 = 5.2747 M₀.
  - The B&B is rigorous. The interval lower bound uses the distance to −a and the inner endpoint |hi| (since hi ≤ 0), and the global lower bound is the minimum over all leaves.
  - The tail bound min(νa²/4, a/2) for k ≥ 21 checks.
- **Note 1 (μ monotonicity in k).** "μ non-increasing in k" (§2, and the 105 v65 amendment) does NOT follow from min|m_k| being non-decreasing, because the numerator |k| grows too. It is not needed, since k = 1..20 are enumerated and the tail bound covers k ≥ 21. Reword it in 105.
- **Note 2 (stale text in 105).** 105 is not yet consistent:
  - l.192 still says "X_e carries H¹(𝒪)".
  - The §5.2 z_ce row (l.210) still reads "Ω-class OPEN".
  - Both must be updated to the v65 slot (global at k ≠ 0).
- **Note 3 (open items).** These remain open:
  - the new L-entry for source 2 (unevaluated);
  - recertification of Y₀^e in n_Ω;
  - the 12 Theorem N uniqueness, which identifies the two definitions of X(ik m);
  - the x̄ inputs ‖∇ū_k‖_{L²(r≥ρ₀)} (Y-ext).
- **Route (b) analysis: correct.** The monomial ikδΩ·v ranges over arbitrary v, so it is not finite-rank.
- **Status.** Item 3 is CLOSED at the level of structure and slot constant; the L-entry and Y₀^e are owed.
