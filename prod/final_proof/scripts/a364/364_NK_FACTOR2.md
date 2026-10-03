# 364 — Sharp NK closing condition: (1−Z₀)² > 2Z₂Y₀ (PROVED)

N0 (01_NK_FRAMEWORK) defines Z₂ as a Lipschitz constant: ‖A(DF(x) − DF(x̄))‖ ≤ Z₂‖x − x̄‖.
With that definition the closing condition is (1−Z₀)² > 2Z₂Y₀, not 4Z₂Y₀.

Proof. Let T(x) = x − A F(x), with A injective (standard; follows from ‖I − A DF(x̄)‖ ≤ Z₀ < 1 as in N0).
On the closed ball B(x̄, r): ‖DT(x)‖ ≤ ‖I − A DF(x̄)‖ + ‖A(DF(x) − DF(x̄))‖ ≤ Z₀ + Z₂ r.
So ‖T(x) − x̄‖ ≤ ‖T(x̄) − x̄‖ + ∫₀¹ ‖DT(x̄ + s(x − x̄))‖ r ds ≤ Y₀ + Z₀ r + Z₂ r²/2.
T maps B into B if p(r) := Z₂r²/2 − (1 − Z₀) r + Y₀ ≤ 0, and is a contraction there if Z₀ + Z₂ r < 1.
p has real roots iff (1 − Z₀)² ≥ 2Z₂Y₀. At r₋ = [(1 − Z₀) − √((1 − Z₀)² − 2Z₂Y₀)]/Z₂ we get Z₀ + Z₂r₋ < 1 under strict
inequality. Banach's fixed point theorem gives a unique zero of F in B(x̄, r₋). ∎
(Same as the Kantorovich condition h = βLη ≤ ½ with β‖·‖ absorbed into A.)

Consistency check: 18_ARCH_RECON (REFEREE 27c, ACCEPT) already uses 2Z₂Y₀ < 1 with Z₂ = ‖A‖·Lip(DF), and Lip(DF) = 2‖B‖ for
quadratic F. 200/235's Z2_par = 2Γ… carries the 2 of the bilinear form, i.e. it is the Lipschitz constant. So the factor is a genuine
gain, not a double count.

Consequence: every Y allowance derived from the "4" (Y_int ≈ 0.75/(4·294·1938) = 3.3e-7, 341; Y ≤ 6.68e-7(1−Z1)²(1−η), 219;
the necessary cap ‖F(x̄)‖ < λ_amp²/4) doubles: Y_int ≈ 6.6e-7, Y ≤ 1.34e-6(1−Z1)²(1−η), cap λ_amp²/2.
Equivalently, at fixed Y the Z budget loosens. Status: PROVED (analytic). Ledger: N0 statement to be read with 364.
