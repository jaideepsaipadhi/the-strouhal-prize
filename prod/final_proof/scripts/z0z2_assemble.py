#!/usr/bin/env python3
"""
z0z2_assemble.py -- NK assembly for the ENERGY route (doc 64_Z0_Z2.md).

Usage:
    python3 z0z2_assemble.py inputs.json            # strict: any null / OPEN input -> INCOMPLETE
    python3 z0z2_assemble.py inputs.json --indicative   # fill nulls with the 'ind' values (verdict is INDICATIVE)
    python3 z0z2_assemble.py --template > z0z2_inputs.json

Model (64 §1-§4):
  X = max over components  {c: certified core J (+exterior/collar slots), t: energy tail T (scale theta_T),
                            g: time tail |k|>=K_tail, e: exterior / far wake}
  Y = sum over components  {S, T}   (theta_Y = 1 WLOG: every Z-product is theta_Y-invariant, 64 §3.3)
  Z0  = max_i sum_j z_ij                         (block row-sum for X-max -> X-max)
  Z2  = max_{i in {S,T}} sum_{j in {S,T}} ||A_ij|| * Lip_j
  Y0  = direct value if given, else max_i sum_j ||A_ij|| * ||F_j(xbar)||
  F exactly quadratic (ARCH-E):  p(r) = Z2/2 r^2 - (1-Z0) r + Y0,
  closes iff Z0 < 1 and (1-Z0)^2 > 2 Z2 Y0 ; radius window [r_minus, min((1-Z0)/Z2, r_cap)).
Inputs: every parameter {"value", "ind", "status", "source"}; entries are Python expressions in the parameter
names plus theta_T, sigma_b.  theta_T and sigma_b are scanned (log grid) to maximise the NK margin.
Float arithmetic only: the verdict is a bookkeeping check; the rigorous version must re-evaluate the
final expressions in interval arithmetic (outward rounding) -- flagged in the output.
"""
import json, math, sys, itertools

RANK = {"PROVED": 0, "RIGOROUS": 0, "COMPUTED-RIGOROUS": 1, "INDICATIVE": 2, "ASSUMED": 3, "OPEN": 4}

def load(path):
    with open(path) as f:
        return json.load(f)

def names_in(expr, params):
    import re
    toks = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", expr))
    return [t for t in toks if t in params]

def resolve(params, indicative):
    vals, stat, missing = {}, {}, []
    for k, p in params.items():
        v = p.get("value")
        s = p.get("status", "OPEN")
        if v is None:
            if indicative and p.get("ind") is not None:
                v, s = p["ind"], ("ASSUMED" if s == "OPEN" else s)
                if RANK.get(s, 4) < 2:
                    s = "INDICATIVE"
            else:
                missing.append(k)
        vals[k] = v
        stat[k] = s
    return vals, stat, missing

def ev(expr, vals, th, sb):
    ns = dict(vals); ns.update(theta_T=th, sigma_b=sb, sqrt=math.sqrt, max=max, min=min, inf=math.inf)
    return float(eval(expr, {"__builtins__": {}}, ns))

def worst(expr, params, stat):
    ns = names_in(expr, params)
    if not ns:
        return "PROVED"
    return max((stat[n] for n in ns), key=lambda s: RANK.get(s, 4))

def assemble(cfg, vals, th, sb):
    act = [e for e in cfg["z0_entries"] if e.get("active", True)]
    rows = {}
    ent = []
    for e in act:
        v = ev(e["expr"], vals, th, sb)
        rows[e["row"]] = rows.get(e["row"], 0.0) + v
        ent.append((e["row"], e["col"], e["name"], v))
    Z0 = max(rows.values())
    A = {k: ev(x, vals, th, sb) for k, x in cfg["A_blocks"].items()}
    lip = {"S": 0.0, "T": 0.0}
    lipent = []
    for L in cfg["lip_rows"]:
        if not L.get("active", True):
            continue
        v = ev(L["expr"], vals, th, sb)
        lip[L["yrow"]] += v
        lipent.append((L["yrow"], L["name"], v))
    z2rows = {i: A[i + "S"] * lip["S"] + A[i + "T"] * lip["T"] for i in ("S", "T")}
    Z2 = max(z2rows.values())
    if cfg.get("Y0_direct") and vals.get("Y0_direct") is not None:
        Y0 = vals["Y0_direct"]
    else:
        F = {"S": vals["F_S"], "T": vals["F_T"]}
        Y0 = max(A[i + "S"] * F["S"] + A[i + "T"] * F["T"] for i in ("S", "T"))
    return dict(Z0=Z0, rows=rows, ent=ent, A=A, lip=lip, lipent=lipent, z2rows=z2rows, Z2=Z2, Y0=Y0)

def radii(Z0, Z2, Y0, rcap):
    if Z0 >= 1:
        return None
    d = (1 - Z0) ** 2 - 2 * Z2 * Y0
    if d <= 0:
        return None
    rm = (1 - Z0 - math.sqrt(d)) / Z2 if Z2 > 0 else Y0 / (1 - Z0)
    rp = (1 - Z0) / Z2 if Z2 > 0 else math.inf
    rp = min(rp, rcap)
    return (rm, rp) if rm < rp else None

def margin(r):
    # NK margin: log of (1-Z0)^2 / (2 Z2 Y0); requires Z0<1
    if r["Z0"] >= 1:
        return -math.inf
    return math.log((1 - r["Z0"]) ** 2 / (2 * r["Z2"] * r["Y0"]))

def main():
    if "--template" in sys.argv:
        print(json.dumps(TEMPLATE, indent=1, ensure_ascii=False)); return
    cfg = load(sys.argv[1])
    indicative = "--indicative" in sys.argv
    params = cfg["params"]
    for a in sys.argv[2:]:            # --set name=value  (sensitivity runs; status -> ASSUMED)
        if a.startswith("--set="):
            k, v = a[6:].split("=")
            params[k]["value"] = float(v); params[k]["status"] = "ASSUMED"
    vals, stat, missing = resolve(params, indicative)
    if missing:
        print("INCOMPLETE: missing inputs (value = null):")
        for m in sorted(missing):
            print(f"   {m:14s} [{params[m].get('status','OPEN')}]  {params[m].get('source','')}")
        print("VERDICT: INCOMPLETE (rerun with --indicative for a plug-in estimate)")
        return 2
    g = cfg.get("scan", {})
    ths = g.get("theta_T", [10 ** (x / 8) for x in range(-16, 57)])
    sbs = g.get("sigma_b", [10 ** (x / 16) for x in range(-16, 49)])
    best = None
    for th, sb in itertools.product(ths, sbs):
        r = assemble(cfg, vals, th, sb)
        m = margin(r)
        if best is None or m > best[0] or (m == best[0] == -math.inf and r["Z0"] < best[3]["Z0"]):
            best = (m, th, sb, r)
    m, th, sb, r = best
    rcap = vals.get("r_cap", math.inf) or math.inf
    print(f"theta_T* = {th:.4g}   sigma_b* = {sb:.4g}   (theta_Y = 1)")
    print("\nZ0 entries (row <- col):")
    for (i, j, n, v) in r["ent"]:
        e = next(e for e in cfg["z0_entries"] if e["name"] == n)
        print(f"   {i}<-{j}  {n:28s} {v:11.4g}  [{worst(e['expr'], params, stat)}]  {e.get('source','')}")
    print("   row sums: " + ", ".join(f"{k}={v:.4g}" for k, v in r["rows"].items()))
    bind0 = max(r["rows"], key=r["rows"].get)
    print(f"Z0 = {r['Z0']:.4g}   (binding row: {bind0})")
    print("\n||A|| blocks: " + ", ".join(f"{k}={v:.4g}" for k, v in r["A"].items()))
    print("Lip rows:")
    for (y, n, v) in r["lipent"]:
        L = next(L for L in cfg["lip_rows"] if L["name"] == n)
        print(f"   ->Y_{y}  {n:28s} {v:11.4g}  [{worst(L['expr'], params, stat)}]")
    print("   Lip_S = %.4g   Lip_T = %.4g" % (r["lip"]["S"], r["lip"]["T"]))
    print("Z2 rows: " + ", ".join(f"{k}={v:.4g}" for k, v in r["z2rows"].items()))
    bind2 = max(r["z2rows"], key=r["z2rows"].get)
    contrib = {f"A_{bind2}S*Lip_S": r["A"][bind2 + "S"] * r["lip"]["S"], f"A_{bind2}T*Lip_T": r["A"][bind2 + "T"] * r["lip"]["T"]}
    print(f"Z2 = {r['Z2']:.4g}  (binding row {bind2}; " + ", ".join(f"{k}={v:.3g}" for k, v in contrib.items()) + ")")
    print(f"Y0 = {r['Y0']:.4g}")
    Anorm = max(r["A"]["SS"], r["A"]["ST"], r["A"]["TS"], r["A"]["TT"])
    if r["Z0"] < 1:
        print(f"residual target ||F(xbar)||_Y < (1-Z0)^2/(2 Z2 ||A||) = {(1-r['Z0'])**2/(2*r['Z2']*Anorm):.3g}")
    tgt = (1 - r["Z0"]) ** 2 / (2 * r["Z2"]) if r["Z0"] < 1 else 0.0
    print(f"\nNK: need Z0 < 1 and 2 Z2 Y0 < (1-Z0)^2 ;  Y0 budget = {tgt:.3g}")
    w = radii(r["Z0"], r["Z2"], r["Y0"], rcap)
    allst = [worst(e["expr"], params, stat) for e in cfg["z0_entries"] if e.get("active", True)]
    allst += [worst(L["expr"], params, stat) for L in cfg["lip_rows"] if L.get("active", True)]
    allst += [worst(x, params, stat) for x in cfg["A_blocks"].values()]
    lvl = max(allst, key=lambda s: RANK.get(s, 4))
    if w:
        print(f"radius window: [{w[0]:.4g}, {w[1]:.4g})")
    if r["Z0"] >= 1:
        why = f"Z0 = {r['Z0']:.3g} >= 1 (row {bind0})"
    elif not w:
        why = f"2 Z2 Y0 = {2*r['Z2']*r['Y0']:.3g} >= (1-Z0)^2 = {(1-r['Z0'])**2:.3g}"
    else:
        why = f"margin x{math.exp(m):.3g}"
    ok = w is not None
    tag = "PROVED-candidate (re-run in interval arithmetic)" if (ok and RANK.get(lvl, 4) <= 1) else lvl
    print(f"VERDICT: {'PASS' if ok else 'FAIL'} [{tag}] -- {why}")
    return 0 if ok else 1

TEMPLATE = None  # filled from z0z2_inputs.json shipped next to this script
if __name__ == "__main__":
    if "--template" in sys.argv:
        import os
        TEMPLATE = load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "z0z2_inputs.json"))
    sys.exit(main() or 0)
