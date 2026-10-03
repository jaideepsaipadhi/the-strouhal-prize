#!/usr/bin/env python3
"""v62b: dd_bounds honours GAL_R (outer radius).  python3 scripts/gal/tests/test_dd_bounds_R.py   (~1-2 min)
For GAL_R in (100, 200, 300): dd_bounds.RDOM == GAL_R; the sections whose r-range depends on R (prim: dd_recip
on [1, R]; gauss: mapped nodes on the R-mesh; runtime: dd vs arb inside the bound; tables) run with their
internal asserts, and the runtime mesh really ends at R."""
import os, sys, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
GAL = os.path.dirname(HERE)
OK = []


def check(name, cond, info=""):
    print(("PASS " if cond else "FAIL ") + name + ("  " + info if info else "")); OK.append(bool(cond))


for R in ("100", "200", "300"):
    env = dict(os.environ, GAL_R=R, OMP_NUM_THREADS="2")
    probe = ("import dd_bounds as DB; from gal_basis import uniform_geometric as u; "
             "print(DB.RDOM, u(2, R=DB.RDOM)[-1][1])")
    out = subprocess.run([sys.executable, "-c", probe], cwd=GAL, env=env, capture_output=True, text=True).stdout.split()
    check(f"GAL_R={R}: RDOM and test-mesh endpoint", out and float(out[0]) == float(R) and float(out[1]) == float(R),
          " ".join(out))
    for sec in ("prim", "gauss", "runtime", "tables"):
        r = subprocess.run([sys.executable, "dd_bounds.py", sec], cwd=GAL, env=env, capture_output=True, text=True,
                           timeout=1200)
        check(f"GAL_R={R}: dd_bounds {sec} (internal asserts)", r.returncode == 0,
              "" if r.returncode == 0 else r.stderr[-300:])
print("%d/%d passed" % (sum(OK), len(OK)))
sys.exit(0 if all(OK) else 1)
