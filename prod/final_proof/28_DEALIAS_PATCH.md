# 28 — Dealiasing patch for the wake flux product (fixes 26_FIXS.md equivariance defect)

**Change** (one line in `Spec.resid`, WAKE branch): the convective ring flux `(psL@DthL.T)*omL` was a pointwise product on
(tau, phi) nodes — aliased, which broke S-equivariance. It now goes through the existing 3/2 machinery:
`cv = self.prod((psL@DthL.T)[:,None,:], omL[:,None,:])[:,0,:]` (i.e. `_trunc(_pad*_pad)`, same as `adv`).

Files: `scripts/spec_core_patched.py`, `scripts/spec_core_dealias.patch` (paths relative to prod dir, `-p0`).

**Sandbox verification (N=24, K=3)** — `symmetrise.py --test`:
| | original | patched |
|---|---|---|
| resid(Sx) vs S resid(x), fixRe/eps | 4.77e-8 | 8.98e-15 |
| J(xs)Sv vs S J(xs)v (FD h=1e-6) | 1.31e-6 | 4.94e-11 (FD floor) |

Band-limited state (|k| ≤ K/2 in tau, |m| ≤ Np/4 in phi): patched vs original resid rel diff = 0.0 (both modes).
Generic random state: 4.35e-8 (the removed aliasing).

**Caveat:** `symmetrise.py`'s path loop inserts `/root/cyl/prod` and `/workspace/orbit65v5` *last*, so they win over the
script's own dir — it always tests the installed `spec_core.py`, not a local copy. Test a patched copy with those two
entries removed (or after applying the patch).

**Pod apply** — do NOT apply while `newton_ff2.py` is running (already imported, but apply after it exits):
```
cd /workspace/orbit65v5 && cp spec_core.py spec_core.py.pre_dealias && patch -p0 --dry-run < spec_core_dealias.patch && patch -p0 < spec_core_dealias.patch
```
(copy `final_proof/scripts/spec_core_dealias.patch` to `/workspace/orbit65v5/` first). Revert: `cp spec_core.py.pre_dealias spec_core.py`.
Note: restarting from an orbit converged with the old resid will show a residual jump ~1e-8 relative (aliasing term).
