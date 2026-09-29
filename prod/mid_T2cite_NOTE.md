# mid-T2-cite — citations for mid_T2reg_LEMMA Step 3, and ASM_THEOREM §2.1 parity patch
(MIDDLE team, write-up only, no runs. Status: awaiting referee.)

## 0. Honesty statement
I cannot open the books from this machine. Items marked [PINNED] are standard citations I am confident of.
Items marked [VERIFY-NUMBER] name the correct result and section, but the exact theorem/lemma numbering
(it differs between Galdi 1994 1st ed. and 2011 2nd ed.) must be checked against the physical text.
To make the proof independent of the uncertain numbers, §3 reduces Step 3 to ONE global theorem on a smooth
bounded domain (the most widely cited form). With that reduction, only the hypotheses matter, not the section.

## 1. Nečas inequality (used for p_k − p̄_k)
Statement. Let 𝒪 ⊂ ℝⁿ be a bounded LIPSCHITZ domain and 1 < q < ∞. There is C = C(𝒪,q) such that for all
p ∈ L^q(𝒪):  ‖p − p̄‖_{L^q(𝒪)} ≤ C ‖∇p‖_{W^{−1,q}(𝒪)}, where W^{−1,q} = (W^{1,q'}_0)'.
Equivalent (duality) form: the Bogovskii right inverse of div, W^{1,q'}_0 → L^{q'}_0, is bounded.
Sources:
- J. Nečas, Les méthodes directes en théorie des équations elliptiques, Masson 1967, Ch. 3 §7 (Lemma 7.1). [VERIFY-NUMBER]
- Galdi 2011, Ch. III: Bogovskii operator, Theorem III.3.1 (existence of v ∈ W^{1,q}_0 with div v = f, ‖v‖_{1,q} ≤ C‖f‖_q,
  bounded Lipschitz/locally-star-shaped domain, 1<q<∞) [VERIFY-NUMBER]; the Nečas inequality follows by duality
  (stated in Galdi Ch. III, §III.3 remarks / exercises) [VERIFY-NUMBER].
- Boyer–Fabrie, Math. Tools for the Study of the Incompressible NS Eqs., Springer 2013, Ch. IV §1 (Nečas / Bogovskii). [VERIFY-NUMBER]
Hypotheses used in Step 3: 𝒪'' = annulus {1<r<R''} — bounded, C^∞ boundary (hence Lipschitz); q ∈ (2,∞) ⊂ (1,∞). SATISFIED.
Constant depends on 𝒪'' and q only; independent of k (k enters only through data). SATISFIED.

## 2. Stokes W^{m+2,q} regularity
(A) Global, bounded smooth domain (Cattabriga; ADN). [PINNED as a result; number VERIFY]
Let 𝒪 ⊂ ℝⁿ, n ≥ 2, bounded with ∂𝒪 ∈ C^{m+2}, 1<q<∞, m ≥ 0. If (u,p) ∈ W^{1,q}×L^q solves
−νΔu + ∇p = f, div u = g, u|_{∂𝒪} = a with f ∈ W^{m,q}, g ∈ W^{m+1,q} (compatible ∫g = ∫a·n), a ∈ W^{m+2−1/q,q}(∂𝒪), then
‖u‖_{m+2,q} + ‖p − p̄‖_{m+1,q} ≤ C(‖f‖_{m,q} + ‖g‖_{m+1,q} + ‖a‖_{m+2−1/q,q(∂𝒪)}), C = C(n,m,q,𝒪,ν).
Sources: L. Cattabriga, Rend. Sem. Mat. Univ. Padova 31 (1961) 308–340 (n=3; the proof is dimension-independent and
n=2 is covered by ADN II); S. Agmon, A. Douglis, L. Nirenberg, Comm. Pure Appl. Math. 17 (1964) 35–92 ("ADN II"),
Theorem 10.5 (L^p a-priori estimates for elliptic systems satisfying the complementing condition) [VERIFY-NUMBER]; the Stokes
system with Dirichlet data is ADN-elliptic with complementing condition (Solonnikov 1964/Temam Prop. I.2.3 remarks).
Galdi 2011: Theorem IV.6.1 (bounded domain, L^q theory, C^{m+2} boundary) [VERIFY-NUMBER].
(B) Local estimates. Galdi 2011 Ch. IV: interior estimates §IV.4 (Theorem IV.4.1 region), estimates near a flat/smooth
boundary portion §IV.5 (Theorem IV.5.1/IV.5.3 region) [VERIFY-NUMBER]. Hypotheses: boundary portion of class C^{m+2}, 1<q<∞,
u vanishing on that portion. Not needed if (A) + §3 is used.

## 3. Reduction of Step 3's local estimate to (A) [PROVED]
Wall-containing annuli 𝒪 ⋐ 𝒪' ⋐ 𝒪'' (radii 1<R<R'<R''). Pick χ ∈ C^∞_c(r<R'), χ=1 on r≤R. Set v = χu_k, π = χ(p_k − p̄_k).
Then −νΔv + ∇π = χf_k − 2ν∇χ·∇u_k − ν(Δχ)u_k + (p_k−p̄_k)∇χ =: F, div v = ∇χ·u_k =: g, v=0 on r=1 and on r=R'.
Compatibility: ∫g = ∫div v = 0 (v vanishes on ∂{1<r<R'}). Apply (A) on the annulus A' = {1<r<R'} (C^∞, bounded, n=2):
‖u_k‖_{W^{m+2,q}(𝒪)} ≤ ‖v‖_{m+2,q(A')} ≤ C(‖f_k‖_{m,q(𝒪')} + ‖u_k‖_{m+1,q(𝒪')} + ‖p_k − p̄_k‖_{W^{m,q}(𝒪')}).
For m=0 the last term is the Nečas term; for m ≥ 1 it is controlled by the H(m) step applied with a slightly larger
annulus (∇p_k ∈ W^{m−1,q} from the previous step + Nečas/Poincaré). Taking finitely many nested annuli per m closes the
induction exactly as in Step 3, with ‖u_k‖_{m+1,q} (not only W^{1,q}) on the right — this is harmless, since the
induction hypothesis H(m+1,·) supplies it. Correction note for mid_T2reg_LEMMA: replace "‖u_k‖_{W^{1,q}(𝒪')}" in the
displayed local estimate by "‖u_k‖_{W^{m+1,q}(𝒪')}" (either form is true for local estimates; the stated one needs (B),
the corrected one needs only (A)). C_m depends on m,q,ν,R,R' only: k-INDEPENDENT (ikΩu_k sits in f_k). ∎

## 4. ASM_THEOREM §2.1 parity typo — PROPOSED PATCH (not applied; ASM file belongs to the assembly team)
Derivation: Fix(S): ω(x₁,−x₂,t+T/2) = −ω(x₁,x₂,t). With ω = Σω_k(x)e^{ikΩt}: e^{ikΩT/2} = e^{iπk} = (−1)^k, so
ω_k(x₁,−x₂) = −(−1)^k ω_k(x₁,x₂). Hence k EVEN (incl. 0): ω_k ODD in x₂; k ODD: ω_k EVEN in x₂.
Consistent with ASSEMBLY_LOG l.246 and ASM_R7_PARITY (symmetry.py: c_{k,−m} = (−1)^{k+1}c_{k,m}), and with physics
(steady wake ω₀ antisymmetric; lift/circulation live at odd k; MIDDLE_LOG l.1582 "even k vanish by x₂-parity").
Replace in ASM_THEOREM.md §2.1 (lines 47–49):
  OLD: - odd k: ω_k is odd in x₂ (antisymmetric class);
       - even k (including 0): ω_k is even in x₂ (symmetric class, which has zero lift and zero circulation; CRUSH §1).
  NEW: - even k (including 0): ψ_k and ω_k are odd in x₂, so its θ-mean, lift and circulation vanish;
       - odd k: ω_k is even in x₂; lift and circulation may be nonzero only at odd k (Fix(S) forces L_k=Γ_k=0 only for even k).
Also §2.1 line 54 ("L and Γ identically 0, no L or Γ border") must be read as "L₀ = Γ₀ = 0 and all even-k L_k, Γ_k = 0";
odd-k circulation is removed by Kelvin/wall-row G_k (MIDDLE_LOG l.1582), not by symmetry. FLAG for assembly referee.
