#!/usr/bin/env python3
# p29fix_diag.py -- list bad OS chunks of a pod run and write a rerun job list using p29fix_bessel.py.  See 95_P29_FIX.md.
#   python3 p29fix_diag.py JOBS LOGDIR NEWLOGDIR [THR] [--all]   (run from the dir holding int_inv_arb.py)
# bad = log missing / no '^OS ' line / nan|inf / any printed value > THR (default 1e3; genuine masses are O(1)).
# v27 (REFEREE 95 (b)): a log WITHOUT the 'P29FIX_UPPER=v27' marker printed MIDPOINTS, so it is not a certified
# upper bound either; --all (or P29_ALL=1) queues every such chunk too (bad ones first), so the merge of NEWLOGDIR
# alone is fully upper-printed.
import sys, re, os
ALL = "--all" in sys.argv or os.environ.get("P29_ALL") == "1"
argv = [a for a in sys.argv if a != "--all"]
jobs, logdir, newdir = argv[1:4]; THR = float(argv[4]) if len(argv) > 4 else 1e3
redo = []
FIX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "p29fix_bessel.py")
bad, out = 0, []
for line in open(jobs):
    m = re.search(r"int_inv_arb\.py\s+(OS\s+[^>]*?)\s*>\s*(\S+)", line)
    if not m: continue
    args, log = m.group(1), m.group(2)
    env = " ".join(t for t in line.split("python3")[0].split() if "=" in t)
    why = None
    if not os.path.exists(log): why = "missing"
    else:
        L = [l for l in open(log) if l.startswith("OS ")]
        if not L: why = "no OS line: " + (open(log).read().strip().splitlines() or [""])[-1][:90]
        else:
            s = L[-1]; nums = [float(x) for x in re.findall(r"'([-+0-9.eE]+|nan|inf)'", s.split(":", 1)[1].replace("'nan'", "'nan'"))]
            if re.search(r"nan|inf'", s.split("L=")[1]) or not nums or max(nums) > THR or any(x != x for x in nums): why = "values " + s.split(":", 2)[-1].strip()[:90]
    nl = os.path.join(newdir, os.path.basename(log))
    cmd = f"{env} python3 -u {FIX} {args} > {nl} 2>&1"
    if why:
        bad += 1
        print(f"BAD {log}: {args} | {why}")
        out.append(cmd)
    elif ALL and "P29FIX_UPPER=v27" not in open(log).read():
        redo.append(cmd)
os.makedirs(newdir, exist_ok=True)
open(os.path.join(newdir, "rerun_jobs.txt"), "w").write("\n".join(out + redo) + ("\n" if out + redo else ""))
print(f"{bad} bad chunks" + (f" + {len(redo)} midpoint-printed good chunks (--all)" if ALL else "")
      + f" -> {os.path.join(newdir, 'rerun_jobs.txt')}")
