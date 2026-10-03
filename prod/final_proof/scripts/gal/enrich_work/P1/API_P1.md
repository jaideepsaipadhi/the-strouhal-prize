## P1 — gal_basis.RadialBasis enrichment (ENRICH_SPEC v90)
- `RadialBasis(elems, p, ..., enrich=(r_e, {k: kappa_k}, minw))` (dict ⇒ v90; list ⇒ frozen v89 path, bit-identical).
  Enriched e: a_e ≥ r_e (−1e-12 tol), h_e·Re κ_1/(2π) ≥ minw, e ≠ lift_elem, e ≠ E−1, p_e ≥ 6. Attributes:
  `n_poly, n_enr, enr_slice, enrich_idx[(e,n)], enr_elems, kap`, `kappa(k)` (missing k ⇒ k·κ_1), `dof_elem`;
  `_pieces[e]` gets `(j, ('X', n))`. `qextra` set as interim hint for the current quad body (P2 owns quad).
- `eval(r, d=0, k=None)`: k=None ⇒ real, enr cols 0 (legacy, bit-identical); k given ⇒ complex; k=0 enr cols 0; k<0 = conj.
- `eval_all(r, d=0, K=None)` → (K+1, nr, n) complex, K default max(kap_dict). `eval_coeffs(c, r, d=0, k=None)`.
- `project(f, dfs=None, npts=None, k=None)`: k≠0 enriched ⇒ weighted least squares (Gram cond ~1e17 at κh≈10, p=12);
  k None/0 ⇒ enr coeffs 0, poly-only normal equations (unchanged when no enrichment).
- SPEC ISSUES: (1) §5.2 GAL_GRADE=40,11 with κ_1=0.42, minw=1: h=11 < 2π/0.42=14.96 ⇒ NO element enriched by default.
  (2) §5.5 unattainable for generic e^{iκr}·envelope: vertex functions stay polynomial, so nodal C² gluing limits
  accuracy; measured enriched vs plain errors equal within 2–5× (h=15,25; p=9..40). Only targets in the W class
  (wave × C²-bubble envelope) reach 1e-10 (tested). Real gain needs vertex (PU) enrichment, which §2 forbids.
  (3) poly bubbles of degree ≳κh nearly span W ⇒ severe ill-conditioning; P5/P6 should expect it.
