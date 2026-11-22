# 478 — "H4" status corrected; the glue term breaks the L² multi-shoot; fix: carry the fast part in the ∂_t-norm

## 0. Label correction

474 listed "H4 (Schwarz) [O]". That is stale: 457 §A replaced Schwarz.
- **A1 [P].** The global split uses Dirichlet modes of D extended by zero. The Π→Q viscous coupling is a traction pairing at r = b, and the pressure drops out.
- **A2 [C].** Velocity ↔ weighted-vorticity glue on a wide annulus [b, b+L].

The one dangerous term is the wall-pressure part J_w of 2∫χχ′ p v_r. Its harmonic modes are c_m r^{−|m|} with |c_m| = ν|ω_m(1)|, so it is driven by the **wall vorticity**. 457/459 bounded it over a period by trace smoothing of the Stokes semigroup:

∫₀ᵀ |ω(1,t)| ≤ C_emb (s/eν)^s T^{1−s}/(1−s) |v₀|, with s > 3/4.

## 1. New gap: that bound does not survive multi-shooting (468/469)

In the cyclic multi-shoot, the step maps R_j act on **arbitrary L² Q-data at each step start**, so the t^{−s} singularity is paid at every step:

∫₀^τ |ω(1,t)| dt ≤ C_emb (s/eν)^s τ^{1−s}/(1−s) |q₀|.

This barely shrinks with τ. At s = 0.8 and τ = 0.01 the factor is about 59 with C_emb ≈ 6. With the annulus prefactor 2ν/(Lb)·√(2π ln((b+L)/b)) ≈ 1e-3 at b = 7, L = 40, the per-step glue is **≈ 0.06|q₀|**.

The per-step contraction is only δτ ≈ 5e-4. **The L² per-step contraction fails by about 100×.** (The single-period use in 457/459 was fine. Breaking the period into steps is what kills it.)

## 2. Fix: the fast part in the time-derivative norm

Let X be the space with |q|_X² := |∂_t q|² + κ|q|², where ∂_t q = L(t)q, so ∂_t q ≍ νAq up to lower order. Then:

**(i) The wall vorticity becomes a norm quantity.** We have |ω(1)|_{L²(wall)} ≤ C_tr2 |Aq| ≲ C_tr2 (|∂_t q| + c|q|_{H¹}), using H² ⊂ H^{3/2+}. So per step,

∫₀^τ |ω(1,t)| ≤ τ C_tr2 sup|q|_X.

This is **linear in τ**, with no singularity. The per-step glue is about 1e-3 · C_tr2 · τ ≈ 5e-3 τ for C_tr2 ≈ 5. That is 10× below δτ = 0.05τ at b = 7, L = 40.

**(ii) The same counts control w = ∂_t q.** w satisfies ∂_t w = L(t)w + (∂_t L)q with the same operator L, so

½ d/dt|w|² = −ã_t(w) + ⟨(∂_t U)·∇q + q·∇∂_t U, w⟩.

The comparison form, and hence the P/Q split and the per-step lemma of 469, apply **verbatim** to w. The extra source is bounded by G₁ := sup(|∂_t U| + |∇∂_t U|) times |q|_{H¹}. Since ∂_t U = Σ ikΩ U_k, its size is about Ω·amplitude(k ≥ 1) ≈ 0.38 · 0.3 ≈ 0.1 in the wake, and it is bounded rigorously by the 465 machinery applied to ∂_t ψ.

**(ii′) Absorbing |q|_{H¹} by weighting.** Bounding |∇q| through the X-norm loses 1/√ν ≈ 5, which gives about 0.5|q|_X, and that is larger than δ. Instead, split q's own dissipation:

ã(q) ≥ θν|∇q|² + (1−θ)a(q) − θs|q|²,

and use 2G₁|∇q||w| ≤ κθν|∇q|² + G₁²|w|²/(κθν).

Requiring G₁²/(κθν) ≤ δ/2 gives **κθ ≥ 2G₁²/(νδ)**. At G₁ = 0.1 and δ = 0.05 this is 10, for example κ = 200 and θ = 0.05.
- q's comparison form then keeps 95% of its viscous term, so the count rises by only about 5%.
- κ only re-weights the norm.

So the w/q system contracts per step at about δ/2 in |w|² + κ|q|². [C] on G₁.

**(iii) Cost.**
- The finite-rank parts are unchanged: the columns are the same trajectories, measured in X.
- One extra coupling G₁ enters κ of 469. With G₁ ≈ 0.1, ν = 0.04 and |q|_{H¹} ≲ |w|/ν + …, the shift is O(0.1), which is comparable to δ. So the slow space may have to grow, since δ_X > G₁ is required. That needs a recount at δ ≈ 0.1–0.15: b = 7 gives n_near ≈ 44–55 (Galerkin), against 39 now.
- The data for NK must lie in D(A). The orbit linearisation already acts on smooth data, so this costs nothing.

**(iv) The mid field.** The weighted vorticity energy contains no pressure, so it needs nothing new. The glue annulus is the only place where X is used for the near part.

## 3. Status

- A2 in multi-shoot form: [C]. It rests on C_tr2 (an explicit H²→wall-trace constant on the annulus, cheaper than C_emb because there is no fractional power) and on G₁ (from 465-type envelopes of ∂_t ψ).
- The count at δ ≈ 0.12 in the X setting is to be recomputed.
- This replaces "H4 [O]" in 474. **No structural [O] remains on the certificate side**, only [C] constants and the code.
