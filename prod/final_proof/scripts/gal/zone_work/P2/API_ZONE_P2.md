## ZONE P2 (gal_core size/env, gal_pc_par key)
- `_env_zone()` -> raw `(r_d_str, M_in, M_out)` or None (GAL_ZONE unset/""/"0").
- `_zone_tok(r_d, M_in, elems, M_out=None, lift=False)` -> `'Z<repr(node)>:<M_in>'`; `'~r'` = nearest node; ValueError on non-node/boundary/lift node/<2 elems per zone/M_in>=M_out.
- `zone_args(tok)` -> `(r_d, M_in)` | None (`Z0`); `zone_env(tok_or_size, M_out=None)` -> GAL_ZONE string ("0" if off).
- `parse_size` dict key `zone=(r_d, M_in)` (absent when off); `size_meta` stores it as a list; `size_str` appends `,Z..` / `,Z0`.
- Refusals: doc80 + zone, X + Z, env M_out != M. `_core_for` sets `Core.zone_args` (P3 builds `Core.zone`). `check_meta` refuses zone mismatch.
- `gal_pc_par.cache_key` hashes `meta['zone']` token; GAL_ZONE stays keyed (not in `_ENV_IGNORE`).
