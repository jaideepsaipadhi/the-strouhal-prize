## SIZE SPEC — radial wave enrichment token (P3, ENRICH_SPEC v90, 2026-10-02)
| form | basis | n_radial |
|---|---|---|
| `E,p,M,K[,Lx][,Gr:h],Xr_e:k1[:k@kap_k...][:wminw]` | make_basis → `RadialBasis(..., enrich=enrich_args(tok, K))` | n_poly + n_enr |
- Env `GAL_ENRICH="r_e,kappa1[,k:kappa_k ...][,w=minw]"` (unset/"0" = off) is the default for string specs only (like
  `GAL_GRADE`); meta dicts / `spec` never take it. `X0` = explicitly off; `size_str` emits `,X0` only when the env is on.
- Canonical token from `_enrich_tok` only: repr floats, complex as `re±imj`, k entries ascending with `@`, entries equal
  to the default k·κ_1 dropped, `:w` omitted when minw = 1. Token order in the string is free; canonical order is
  `E,p,M,K[,Lx][,G..][,X..]`.
- `enrich_args(tok, K=None)` → `(r_e, {k: kappa_k}, minw)`; with K the dict is filled for k = 1..K. Legacy v89 `W…`
  tokens still parse (frozen) and return the old `(r_e, [kappa...], minw)` list form; W ≠ X specs.
- `_core_for` tags `Core.enrich_tok` (None if off). `gal_pc_par.cache_key` adds `meta['enrich']` only when on ⇒ with
  GAL_ENRICH unset size_str / x_len / cache meta are bit-identical. `GAL_PC_THREADS`, `GAL_PC_CORES`, `GAL_PC_THR_GB`
  are in `_ENV_IGNORE` (speed only).
- `check_meta` refuses any spec mismatch incl. enrichment token (also for spec-less meta dicts carrying `enrich`);
  doc80 + enrichment → ValueError.
- Tests: `python3 enrich_work/P3/tests/test_enrich_P3.py` (8 tests, ~2 s).
