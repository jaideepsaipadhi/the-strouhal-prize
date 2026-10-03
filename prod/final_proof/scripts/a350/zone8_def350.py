"""ZONE_SPEC sec.11 #8 (v2, Fix B): zone band-edge acceptance from three def350 --json outputs (per_element B_edge, M_e).
usage: python3 zone8_def350.py ZONE.json SINGLE_MIN.json SINGLE_MOUT.json [--res=0.1] [--cons=1.5] [--gain=10]
  (A) consistency (gated): inner elements: zone B_edge / single(M_in) B_edge <= cons (final test: one-sided -- the zone is
                            routinely BETTER than single M_in inside r_d because the single-M_in orbit is globally wrong,
                            e.g. R=100 M=12 has Omega off by 4%; a ratio < 1/cons is reported, not failed);
                            outer elements: zone B_edge <= cons * single(M_out) B_edge   (zone never worse than M_out there)
  (B) gain where M_out resolves (gated when non-empty): E_res = outer e with single(M_out) B_edge/B_sm <= res;
      on E_res: single(M_in) B_edge / zone B_edge >= gain.  E_res empty -> 'N/A' (M_out does not resolve the wake on any
      outer element; the tiny R=300 case is like this -- not a zone defect).  Aggregate outer drop is reported, not gated.
All three orbits must use the same DtN convention / R / grading.  Exit 0 = PASS (or B N/A), 1 = FAIL."""
import sys, json, math
a = [x for x in sys.argv[1:] if not x.startswith('--')]
o = dict((x[2:].split('=') + ['1'])[:2] for x in sys.argv[1:] if x.startswith('--'))
RES, CONS, GAIN = float(o.get('res', 0.1)), float(o.get('cons', 1.5)), float(o.get('gain', 10))
Z, S, T = [json.load(open(f)) for f in a[:3]]
z, s, t = Z['per_element'], S['per_element'], T['per_element']
assert len(z) == len(s) == len(t) and 'B_edge' in z[0], 'need def350 >= Fix B (per_element B_edge; single-zone runs need def350 --edge) on identical meshes'
Min, Mout = Z['zone']['M_in'], Z['zone']['M_out']
okA, Eres, tz, ts = True, [], 0.0, 0.0
print(' e   [ra, rb]     M_e  zone      s(M_in)   s(M_out)  s(Mout) edge/Bsm  check')
for ez, es, et in zip(z, s, t):
    inner = ez['M_e'] == Min
    if inner:
        r = ez['B_edge'] / max(es['B_edge'], 1e-300); v = r <= CONS; tag = 'A in  z/s(M_in)=%.2f' % r + (' (zone better: outer M_out fixes the global orbit)' if r < 1 / CONS else '')
    else:
        r = ez['B_edge'] / max(et['B_edge'], 1e-300); v = r <= CONS; tag = 'A out z/s(M_out)=%.2f' % r
        tz += ez['B_edge'] ** 2; ts += es['B_edge'] ** 2
        rel = et['B_edge'] / max(et['B_sm'], 1e-300)
        if rel <= RES: Eres.append((ez, es)); tag += '  [M_out resolves: gain %.1f]' % (es['B_edge'] / max(ez['B_edge'], 1e-300))
    okA &= v
    print(f"{ez['e']:2d} [{ez['ra']:6.1f},{ez['rb']:6.1f}] {ez['M_e']:4d}  {ez['B_edge']:.2e}  {es['B_edge']:.2e}  {et['B_edge']:.2e}  "
          f"{et['B_edge'] / max(et['B_sm'], 1e-300):5.2f}   {tag} {'ok' if v else 'FAIL'}")
print(f"(A) consistency (cons {CONS}): {'PASS' if okA else 'FAIL'}")
if Eres:
    g = min(es['B_edge'] / max(ez['B_edge'], 1e-300) for ez, es in Eres); okB = g >= GAIN
    print(f"(B) {len(Eres)} outer elements resolved by M_out={Mout} (edge/B_sm <= {RES}); min gain vs M_in={Min}: {g:.1f}x  "
          f"(need >= {GAIN}) {'PASS' if okB else 'FAIL'}")
else:
    okB = True
    print(f"(B) N/A: no outer element resolved by M_out={Mout} (single-zone M_out edge/B_sm > {RES} everywhere outside r_d)")
print(f"    aggregate outer band edge (reported, not gated): zone {math.sqrt(tz):.3e} vs M_in {math.sqrt(ts):.3e} -> {math.sqrt(ts / max(tz, 1e-300)):.1f}x")
print('ZONE #8 v2:', 'PASS' if okA and okB else 'FAIL')
sys.exit(0 if okA and okB else 1)
