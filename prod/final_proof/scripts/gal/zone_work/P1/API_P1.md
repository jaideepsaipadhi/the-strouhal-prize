## ZONE P1 — gal_zone.py
- `ZoneLayout(basis, K, r_d, M_in, M_out, parity=-1)`: `.i_d`, `.r_d` (node value), `.elem_M` (E,), `.act` (2M_out+1, n) bool,
  `.out_idx`, `.n_out`, `.n`, `.L` (field length), `.x_len` (= L+1, incl. Omega), `.n_m(m)`, `.idx(m)`, `.mask(c)`,
  `.pack(c)->(L,)` (field part only, no Omega), `.unpack(v)->dense c`, `.zone_of_point(r)` (r_d itself -> 0 = inner).
- `zone_bounds(basis, r_d) -> (i_d, r_node)`: ValueError unless interior non-lift node, >= 2 elems per zone. Uses basis.node_index if present (P4).
- `fixS_mrows(K, M)`: local fallback; defers to gf.fixS_mrows (P4) when present.
- Outer-active dofs are derived from element supports (basis._pieces), so they need no P4 `.support`. Enriched (X) bases raise ValueError.
- Production counts: n_out = 252 at r_d = 72.5 (x_len 2 464 905), 264 at r_d = 61.67.
