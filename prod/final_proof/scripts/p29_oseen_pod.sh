#!/usr/bin/env bash
# p29_oseen_pod.sh — the OPEN arb runs of 29 §3 (Oseen masses + D-integrals), for the pod. See 53_HOUSEKEEPING §1.
# All jobs: python-flint >= 0.9 (arb), single-threaded, < 1 GB each. Run from final_proof/cert (needs int_inv_arb.py only).
#   cd <final_proof>/cert && bash ../scripts/p29_oseen_pod.sh [NPAR]      (NPAR parallel jobs, default 16)
# Wall-clock estimates (sandbox-measured unit costs: OS ≈ 0.2-0.5 s per radial step at k=26 near rho≈3,
#   ~12 s per 0.05 in rho at rho≈2.8; D ≈ 0.7 s/box near the wall, up to ~3 s/box far out):
#   (i)   k=26 outer chunks            3 jobs x ~5 min
#   (ii)  OS full range, 2 Omega x 5 k 10 jobs: k=300,600 ~5-15 min; k=100 ~30-60 min; k=26,60 ~1.5-3 h (dr<=0.002 to L≈26/18,
#         theta steps grow like sqrt(rho/2nu)).  k=26 at 0.42 is split in rho to cap wall time.
#   (iii) near D 672 boxes / 8 chunks: ~2 min each.  (iv-a) mid 14369 boxes / 48 chunks: ~5-15 min each.
#   (iv-b) far 12651 boxes / 99 chunks: ~20-40 min each (~50 core-h).   Total with NPAR=16: ~4-5 h.  Memory < 1 GB/job.
# Take the MAX over logs for D (each log prints the max per integral and its x0-box); SUM the rho-chunks for OS.
set -u
NPAR=${1:-16}
command -v python3 >/dev/null && python3 -c "import flint" || { echo "need python-flint"; exit 1; }
[ -f int_inv_arb.py ] || { echo "run from final_proof/cert"; exit 1; }
mkdir -p p29_logs
jobs_file=p29_logs/jobs.txt; : > "$jobs_file"
# (i) k=26, Omega=0.42: tighten the W/W^2 rows (29 §2.2): rho in [2.8,4] in 0.4 chunks + tail from L=4
for r in "2.8 3.2" "3.2 3.6" "3.6 4.0" "4.0 inf"; do set -- $r
  echo "python3 -u int_inv_arb.py OS 0.42 26 $1 $2 4 > p29_logs/o26_outer_$1.log 2>&1" >> "$jobs_file"; done
# (ii) Oseen masses, full radial range (default L), both Omega endpoints; k=26/60 split at rho=1,3,8 so no job exceeds ~1 h
for O in 0.42 0.52; do
  for k in 26 60; do
    for r in "0 1" "1 3" "3 8" "8 inf"; do set -- $r
      echo "python3 -u int_inv_arb.py OS $O $k $1 $2 > p29_logs/os_${O}_${k}_$1.log 2>&1" >> "$jobs_file"; done
  done
  for k in 100 300 600; do
    echo "python3 -u int_inv_arb.py OS $O $k 0 inf > p29_logs/os_${O}_${k}_full.log 2>&1" >> "$jobs_file"; done
done
# (iii)-(iv) D-integrals.  REVISED 53 §1.3 (sandbox tests): the default grid is only usable for r <= 6.47; beyond that the
#   loss is first the x0-box width (r ~ 11 upstream: default box CBS 22.7; D_H=0.5 box 12.7 at default cells, 10.1 with
#   RHO 1.01/NPHI 1024), then, for r >~ 48, the integration cells (r = 100 edge: D_H=1 & 1.01/1024 -> 22.5; 1.003/4096 -> 16.95).
# (iii)  near: default grid, boxes 0..671 = r in [1, 6.471]            8 chunks of 84      (~1 s/box)
for i in $(seq 0 7); do
  echo "D_VERBOSE=1 python3 -u int_inv_arb.py D $((i*84)) $(((i+1)*84)) > p29_logs/Dnear_$i.log 2>&1" >> "$jobs_file"; done
# (iv-a) mid: D_H=0.5 grid (64285 boxes), boxes 735..15103 = r in [6.471, 47.97], default cells   48 chunks of 300 (~1-3 s/box)
for i in $(seq 0 47); do a=$((735+i*300)); b=$((a+300)); [ $b -gt 15104 ] && b=15104
  echo "D_H=0.5 python3 -u int_inv_arb.py D $a $b > p29_logs/Dmid_$i.log 2>&1" >> "$jobs_file"; done
# (iv-b) far: D_H=1 grid (16871 boxes), boxes 4220..16870 = r in [46.94, 100], cells FAR_RHO/FAR_NPHI (default 1.01/1024,
#   ~10-20 s/box, ~50 core-h; 1.003/4096 gives ~17 instead of ~22.5 at the r=100 edge but costs ~13x)   99 chunks of 128
for i in $(seq 0 98); do a=$((4220+i*128)); b=$((a+128)); [ $b -gt 16871 ] && b=16871
  echo "D_H=1 D_RHO=${FAR_RHO:-1.01} D_NPHI=${FAR_NPHI:-1024} python3 -u int_inv_arb.py D $a $b > p29_logs/Dfar_$i.log 2>&1" >> "$jobs_file"; done
echo "$(wc -l < "$jobs_file") jobs, $NPAR parallel; start $(date)"
xargs -P "$NPAR" -I{} bash -c "{}" < "$jobs_file"
echo "done $(date)"
# ---- summaries
echo "== D-integrals: certified sup over 1<=|x0|<=100 = MAX of the three lines per integral (near / mid / far overlap is harmless)"
for J in J1 CBS J2 J2b IW IW1; do for part in Dnear Dmid Dfar; do
  echo -n "  $J $part:"; grep -h "^  $J <=" p29_logs/${part}_*.log | sort -g -k3 | tail -1; done; done
n_ok=$(grep -l "^  IW1 <=" p29_logs/D{near,mid,far}_*.log | wc -l); echo "  completed D logs: $n_ok of 155 (all must be complete)"
echo "== Oseen: per-chunk arb upper bounds (sum the chunks of a (Omega,k); add 3e-4 print-rounding slack per 29 §4)"
grep -h "^OS " p29_logs/o26_outer_*.log p29_logs/os_*.log
