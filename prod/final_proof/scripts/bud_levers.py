"""bud_levers.py (161) -- which single factor most improves the core budget, and robustness checks.
Y_core ~ (1-Z)^2 / (2 L C_core^2 sigma_core^2)  (core is Gmax band).  Usage: python3 bud_levers.py
"""
import math
import bud_budget as bb

base = dict(s=60.5, C=1.72e4)
r0 = bb.resolution(base["s"], base["C"])
print("base sigma=60.5 C=1.72e4: Y_core=%.2e M=%d K=%d |R|pack=%.2e" % (r0["Y_core"], r0["M_need"], r0["K_need"], r0["R_packed"]))
levers = [
    ("sigma_3(k=1) 60.5 -> 7.9  (bordered-Floquet rho_R' = O(1), 127-Y restored)", dict(s=7.9, C=1.72e4), 1.0),
    ("sigma_3(k=1) 60.5 -> 4.97 (k=1 as good as k=2)", dict(s=4.97, C=1.72e4), 1.0),
    ("C_core 1.72e4 -> 3000 (bordered coupled at M>=16 lands at 109 placeholder)", dict(s=60.5, C=3000), 1.0),
    ("C_core 1.72e4 -> 470", dict(s=60.5, C=470), 1.0),
    ("L 5.56 -> 0.56 (x10 sharper Lip; lower bound 0.02)", dict(s=60.5, C=1.72e4), 0.1),
]
for name, p, lf in levers:
    Lsave = bb.L; bb.L = bb.L * lf
    r = bb.resolution(p["s"], p["C"]); bb.L = Lsave
    print("%-78s gain x%8.1f  Y_core=%.2e  M=%d K=%d |R|pack=%.2e" % (name, r["Y_core"] / r0["Y_core"], r["Y_core"], r["M_need"], r["K_need"], r["R_packed"]))

# robustness: radial defect booked entirely to the core band instead of band 9-16
for s, C in ((60.5, 1.72e4), (7.9, 3000)):
    r = bb.resolution(s, C)
    dp = bb.need(lambda d: bb.defect_radial_doc80(d), r["Y_core"] / math.sqrt(3), -30, 60)
    print("radial-in-core check sigma=%.1f C=%.3g: dp_last needed = %s (vs %s when booked to k=9-16)" % (s, C, dp, r["dp_last"]))
# scaled-norm conversion (141's dual-H^2 proxy) for the time tail
for s, C in ((60.5, 1.72e4),):
    r = bb.resolution(s, C)
    K = bb.need(lambda k: bb.defect_time(k, "scaled"), r["Y_tail"], 16, 200)
    print("time tail with scaled conversion: K_need=%d (raw: %d)" % (K, r["K_need"]))
# uniform (140-style) budget: what K, dp would be needed if every band had to meet Y_uniform
r = bb.resolution(60.5, 1.72e4)
print("uniform-budget comparison: K_need=%s dp_last=%s" % (
    bb.need(lambda k: bb.defect_time(k), r["Y_uniform"], 16, 200), bb.need(lambda d: bb.defect_radial_doc80(d), r["Y_uniform"], -30, 60)))
