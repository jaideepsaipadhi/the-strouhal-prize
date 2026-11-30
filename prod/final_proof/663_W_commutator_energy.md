# 663 — W-weight commutator in the energy identity: gradient constants ×1.44, contraction 0.03 → ~0.06

Weighted unknown v = Ww, a = ∇ln W. Conjugating B = ikΩ + u_W·∇ − νΔ (+ iκδ in the envelope):
W B W⁻¹ v = Bv − (u_W·a)v + 2ν a·∇v + ν(WΔW⁻¹)v.
Taking real parts, with Re⟨2a·∇v, v⟩ = −⟨(div a)v, v⟩:
Re⟨WBW⁻¹v, v⟩ = ν‖∇v‖² − ∫(u_W·a)|v|² + ν∫(WΔW⁻¹ − div a)|v|².

Bounds on x ≥ 200 for W = √(1+r)·√(1+r−x):
- ∂ₓln√(1+r) ≤ 1/(2x) ≤ 2.5e-3;
- |∂ₓln√(1+r−x)| = |x/r − 1|/(2(1+r−x)) ≤ 1/(2x) (using r−x ≈ y²/2x);
- |∂_y ln W| ≤ 1/√(2x)·½ ≤ 0.025;
- so |u_W·a| ≤ 5.1e-3 (|u_W| ≤ 1.01), and the ν-terms are ≤ ν·O(|a|² + |∇a|) ≤ 0.04·1e-3.
Hence ν‖∇v‖² ≤ ‖Wg‖‖v‖ + 5.2e-3‖v‖². With ‖v‖ ≤ 215‖Wg‖ this gives ν‖∇v‖² ≤ 2.12‖Wg‖‖v‖, and
‖W∇w‖ ≤ ‖∇v‖ + 0.025‖v‖.

| quantity | 660–661 | with commutator |
|---|---|---|
| ‖B₁⁻¹∇‖_W | 73 | 106 |
| ‖B₂⁻¹∇‖_W | 38 | 55 |
| c_u near part | 0.060 | 0.072 (+0.025 shift: 0.074) |
| c_u | 0.105 | 0.119 |
| self-interaction δr₁/r₁ at r₁ = 0.017 | 0.018 | 2·106·55·0.119²·(0.017)² ≈ **0.048** |
| total exterior contraction | 0.03 | **≈ 0.06** |

The adjoint chain needs the same treatment. It is symmetric: −u·a instead of +, and the bound is unchanged.
Slaved-exterior contraction ≈ 0.06, NK margin ≈ 14× (662), both unchanged in substance.
