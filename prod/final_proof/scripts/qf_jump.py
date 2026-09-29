"""80 §4.2: M-jumps (ring-variable M_e, 54 §1.2 bookkeeping) make J and T_B degenerate.
Two-element test [12,20,28], p=32, M=(100,300) and reversed, node rule 'max' (54) and 'min';
then the real 71 ring layout at m = M_e values. Float, INDICATIVE (truncated T => sin2 is an UPPER bound)."""
import qf_oblique as q
from qf_common import *
for rule in ["max", "min"]:
    q.NODE_RULE = rule
    for m in [101, 120, 200, 300]:
        for name, (E, P, M) in {"jump": ([12, 20, 28], [32, 32], [100, 300]),
                                "jump_rev": ([12, 20, 28], [32, 32], [300, 100]),
                                "no_jump": ([12, 20, 28], [32, 32], [300, 300])}.items():
            g, per = q.angles(E, P, M, m, 16)
            print("rule=%s m=%3d %-8s sin2_global=%.2e per-element %s" % (rule, m, name, g, ["%.3f" % x for x in per]), flush=True)
q.NODE_RULE = "max"
M = ring_M(EDGES, TARGET)
for m in [0, 91, 92, 145, 146, 212, 263]:
    g, per = q.angles(EDGES, P_71, M, m, 16)
    i = min(range(len(per)), key=lambda j: per[j])
    print("71 ring layout m=%3d sin2_global=%.2e binder [%g,%g] %.3e" % (m, g, EDGES[i], EDGES[i+1], per[i]), flush=True)
