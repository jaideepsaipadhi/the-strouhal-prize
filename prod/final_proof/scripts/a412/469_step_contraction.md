# 469 — Per-step contraction lemma, constants, and the cost trade-off (makes 468 quantitative)

## Lemma (short-step contraction on Q)

**Setting.** Let ã_t(v) = ν|∇v|² + ⟨S(t)v, v⟩ ≥ a(v) := ν|∇v|² − ⟨s v, v⟩, where s = sup_t|λ(S)| is the 465 envelope.
- Let P be spanned by Ritz eigenvectors of a, and Q := P^{⊥_b}.
- Suppose a(q) ≥ δ|q|² on Q. This is what the counts certify.

**Constants.** Take δ' < δ and set

κ := δ' − λ_min(a|_P) + ‖QAP‖²/(δ − δ'),   c := sup_t ‖L(t)*|_P‖,   E_τ := e^{(κ−δ')τ}.

**Claim.** For q₀ ∈ Q,

‖QΦ(τ)q₀‖² ≤ e^{−2δ'τ} + (2/3) κ c² τ³ E_τ² |q₀|².

**Proof.**
1. By the Schur complement of the block form of a − δ' + κΠ (Q-block ≥ δ − δ' > 0), a(v) ≥ δ'|v|² − κ|Pv|² for all v.
2. Hence d/dt|v|² ≤ −2δ'|v|² + 2κ|Pv|², and therefore |v(t)| ≤ E_t.
3. For p ∈ P fixed in time, d/dt⟨p, v⟩ = ⟨L*p, v⟩, so |Pv(t)| ≤ c·t·E_t. Here Pv(0) = 0, and L*p ∈ L² because p is smooth.
4. Insert into step 2 and use Duhamel. ∎

‖QAP‖ is the Galerkin residual of the Ritz vectors. It is tiny, and it is computable in L² because Ap is smooth.

## Near-field constants (b = 14, rough)

| quantity | value | basis |
|---|---|---|
| λ_min | ≈ −0.37 | head |
| κ | ≈ δ' + 0.37 | |
| c | ≈ 25 | ν\|A_S p\| ≲ 8 (λ_p ≲ 200), \|U\|\|∇p\| ≲ 14, \|∇U\|\|p\| ≲ 3.3 |

Contraction needs τ² < 3δ'/(κc²). With δ' = δ/2 = 0.025, this gives **τ ≲ 0.012–0.017**, i.e. about 1000–1400 steps per period.

As τ → 0 the decay rate per unit time tends to δ'. A practical rate is about δ/4.

## Margin versus size

Near field (Galerkin, M = 36; the rigorous route adds about 30%):

| δ | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 0.8 | 1.2 | 2 |
|---|---|---|---|---|---|---|---|---|
| n | 92 | 145 | 258 | 372 | 586 | 859 | 1163 | 1650 |

Mid field (per-phase count; the phase union is about 2.3×):

| δ | 0.01 | 0.05 | 0.1 | 0.2 | 0.3 |
|---|---|---|---|---|---|
| n | 16 | 128 | 336 | 739 | 1138 |

At δ = 0.5 the mid field saturates the ξ ≤ 3 basis. The rate is capped physically at about ηU_x ≈ 0.02, because convective export is skew and does not show up in the energy.

## Cost

Each column has to be integrated for K ≈ (ln(prefactor/target)) / (rate·T) periods.

- **The whole system decays at the slowest zone's rate, so the mid field sets K.**
  - At δ_mid = 0.01 the rate is about 0.0025–0.005, giving K ≈ 120–250 periods.
  - At δ_mid = 0.05 the rate is about 0.0125, giving K ≈ 50.
- **Total:** (n_near + n_mid)·K is about (127 + 36)·120 ≈ **2·10⁴** or (127 + 128·2.3)·50 ≈ **2·10⁴** period-integrations. That is flat in the choice, about 2·10⁴ either way.
- **Correction:** the earlier figure (3–4·10³, in 468) assumed rate ≈ δ. That was optimistic by about 5×.

## Bottom line

- It is tractable only as a parallel batch job. This is 2·10⁴ validated linear period-integrations, against 1.3·10³ in 456's (unjustified) single-period version.
- The bottleneck is the **mid-field energy rate**. Any mechanism that certifies mid-field decay faster than ηU_x divides the whole cost proportionally. The candidates are:
  - a steeper weight η, which needs the far-wake interface rechecked;
  - an advective, non-energy decay estimate, such as a characteristics / transport bound for the export through x = X.

  That is the highest-leverage open mathematics on the certification side.
