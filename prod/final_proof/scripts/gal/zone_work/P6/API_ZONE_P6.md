## ZONE P6 (gal_pc / gal_pc_par / gal_pcmf, v93)
- `OseenPC`: `C.zone` set => per k compact active (m,j) set (m-major, j asc), N_k = sum_m n_m; slab assembly (ZONE_SLAB=16 m;
  uses `J.block(..., compact=True)` {(m signed, dm): (n_m, n_{m+dm})}, else dense-row restriction fallback); closure kept/band
  restricted to active columns, Woodbury rows/Vc restricted; f32 => LU complex64 AND Woodbury Z complex64.
  `GAL_PC_REFINE=k` (default 0): k f64 refinement steps vs B_eq (complex64, +~1.7 GB production; modelled as refine_B).
  apply/_field take zone-packed vectors (ZoneLayout.pack/unpack); J.border vectors of single-zone length are restricted.
  `C.zone is None` => bitwise the v92 PC. Pool/threads paths unchanged (bitwise P,T-independent, tested).
- `pc_memory_gb(size)`: Z token => `_oseen_zone_memory` (mode oseen only, else ValueError); detail adds N_k, n_out, x_len,
  krylov = 8 x_len (restart+20), parent 2 GB, production. `zone_layout(size)`, `_zone_split(size)`.
- CLI `python3 gal_pc.py memory SIZE 1 --mode oseen --dtype f32 [--restart 60] [--cap 55]`: prints `production:` line; exit by production vs cap.
- gal_pc_par: cache_key meta "zone"; cache stores/loads B_eq. gal_pcmf: zone refused (NotImplementedError).
