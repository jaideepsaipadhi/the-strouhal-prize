#!/bin/bash
# final300.sh -- one-shot FINAL R=300 orbit on a GRADED mesh with exact DtN rows at every k, then automatic acceptance.
#   0) regression  1) seed  2) exact k=0 table + k=1..8 tables at Omega*  3) Newton to |R|<=TOL  4) re-anchor if |Om-Om*|>1e-5
#   5) def350 per element -> 351 regional targets   6) resid340 boundary-layer check   7) jcheck   -> PASS/FAIL summary
# Usage (from anywhere; paths relative to this file):
#   SEED=/workspace/<graded newton>.npz GRADE=40,11 E=8 nohup bash final300.sh > /workspace/final300.out 2>&1 &
#   tail -30 /workspace/final300.out
# Parameters (env):  GRADE=r_switch,h (40,11)  E = #geometric elements on [1,r_switch] (8 -> 8+24 = 32 elems)
#   P=14 M=128 K=8  TOL=1e-11  SEED (default: newest $W/*G40*.npz-ish, see below)  FALLBACK=$W/R300_orbit_23_14_128_8_exact.npz
#   PROCS=14 (table builds)  PCP=9 (PC procs; with ZONE: 1 and GAL_PC_DTYPE=f32 unless PCP/PC_DTYPE given -- memory budget)  JCHECK=1 (0 = skip; slow)  JC_HOURS=3  NEL=4 (resid340 window, elements)
#   ZONE="~61.67,192,400" (production default after v93 integration: r_d = node 61.67 of G8:4.5:40:11; 72.5 gives inner
#        defect ~4e-5 > 1.6e-5 at M_in=192 -- ZONE_SPEC sec.1 accuracy flag) (ZONE_SPEC v93: two-zone angular split r_d,M_in,M_out; M_out must equal M; passed as GAL_ZONE to
#        every POST-Newton step too: newton, def350, resid340/trace232, jcheck -- the latter three take it from the orbit's
#        meta via gc.zone_env, so they always match the checkpoint; never to DNS/orbit300; unset = single zone, bit-identical)
#   DRY=1  tiny end-to-end local run (Fix B): W=scratch, 6,10,24,2 G40,15 ZONE=~60,12,24 TOL=1e-10, 2 procs, MEMCAP 6,
#        SEED=$DRY_SEED (default /tmp/claude-0/zv/s12.npz), JC_HOURS=1, NEL=4; def350 regional targets are reported but a
#        dry run only requires def350 to RUN (zone lines + json). Production verdict logic is unchanged when DRY is unset.
#   ZONE8=proxy|full|0 spec #8 band-edge gain, step 8 (only when ZONE is set).  Production default proxy, DRY default full.
#        Both truncate the zone orbit to single-zone M_in (a350/zone8_proxy.py) and judge with
#        a350/zone8_def350.py ZONE.json S_Min.json ZONE.json --res=0.05 (the zone orbit is the M_out reference on outer
#        elements: single M_out=400 does not fit).  proxy: S_Min = def350 of the TRUNCATED orbit (no Newton; cheap; a
#        conservative lower bound on the gain -- R=100 check: 11.0x/7.2x vs true 15.6x/10.6x) -> REPORTED, not gated.
#        full: S_Min converged by a CHILD final300.sh (M=M_in, ZONE=0, its own k=0..K tables at M_in, JCHECK=0, GMRES 40/2,
#        PC dtype ZONE8_DTYPE=f64) -> GATED.  DRY only: at production the single-zone M_in=192 reference needs f64 (single-zone
#        f32 diverges at k=0; only the zone path has the k=0 complex128 fix) = ~79 GB PC, so full is refused there (ZONE8_FORCE=1).
#   TARGETS="1,9,4.5e-7;9,45,2.2e-6;45,190,1.6e-5;190,300,6.9e-6"  (351 sec.5: S2=[3,6], pressure-free, regional)
set -u
DRY=${DRY:-0}
if [ "$DRY" = 1 ]; then
  : ${W:=/tmp/claude-0/f300dry}; : ${GRADE:=40,15}; : ${E:=6}; : ${P:=10}; : ${M:=24}; : ${K:=2}; : ${TOL:=1e-10}
  : ${ZONE:="~60,12,24"}; : ${SEED:=${DRY_SEED:-/tmp/claude-0/zv/s12.npz}}; : ${PROCS:=2}; : ${PCP:=1}; : ${JC_HOURS:=1}
  : ${NEL:=4}; : ${ZONE8:=full}; : ${MEMCAP:=6}; : ${PC_CAP:=6}; : ${D350_THREADS:=2}; mkdir -p $W
fi
cd "$(dirname "$0")"; G=$PWD; S=$(cd .. && pwd)
W=${W:-/workspace}; GRADE=${GRADE:-40,11}; E=${E:-8}; P=${P:-14}; M=${M:-128}; K=${K:-8}; TOL=${TOL:-1e-11}
PCP_SET=${PCP:-}; PROCS=${PROCS:-14}; PCP=${PCP:-9}; JCHECK=${JCHECK:-1}; JC_HOURS=${JC_HOURS:-3}; NEL=${NEL:-4}
MEMCAP=${MEMCAP:-60}; PC_CAP=${PC_CAP:-55}; D350_THREADS=${D350_THREADS:-14}
TARGETS=${TARGETS:-"1,9,4.5e-7;9,45,2.2e-6;45,190,1.6e-5;190,300,6.9e-6"}
ZONE=${ZONE:-}; unset GAL_ZONE          # v93: zone only via ZONE=, only for newton/def350/defect_dd
SIZE=$E,$P,$M,$K; TAG=${GRADE/,/_}_${E}_${P}_${M}_${K}
if [ -n "$ZONE" ] && [ "$ZONE" != 0 ]; then
  ZM=${ZONE##*,}; [ "$ZM" = "$M" ] || { echo "[final300] ZONE M_out=$ZM != M=$M (ZONE_SPEC sec.1)"; exit 6; }
  ZT=${ZONE//\~/}; TAG=${TAG}_Z${ZT//,/_}
else ZONE=; fi
OUT=$W/R300_final_G$TAG.npz; LOG=$W/final300_G$TAG; mkdir -p $LOG
export GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_GRADE=$GRADE GAL_DTN_K0=arb GAL_DTN_KNZ=arb \
       OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GAL_THREADS=1 \
       GAL_PC_PROCS=$PCP GAL_ETA_MAX=1e-2 GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_PC_CAP_GB=$PC_CAP
# final test: the zone memory budget (52.98 GB @ production) assumes f32 LU + the SEQUENTIAL implicit-Woodbury PC path.
# PCP>1 (gal_pc_par) stores Z, f64 doubles the LU (97 GB) -> PC build aborts.  Zone => f32 and PCP=1 unless set explicitly.
if [ -n "$ZONE" ]; then export GAL_PC_DTYPE=${PC_DTYPE:-f32}; [ -z "${PCP_SET:-}" ] && export GAL_PC_PROCS=${ZPCP:-1}; fi
CACHE=${GAL_DTN_CACHE:-$G/_dtncache}; mkdir -p $CACHE
say() { echo "[final300 $(date +%H:%M)] $*"; }
declare -A V   # verdicts
py() { python3 -c "$@"; }

# 0) regression (2 min) -------------------------------------------------------------------------------------------------
say "0) regression"
( GAL_DTN_K0=off GAL_DTN_KNZ=off GAL_GRADE= python3 tests/test_bc.py > $LOG/test_bc.log 2>&1 && cd ../a326 && GAL_DTN_K0=off GAL_DTN_KNZ=off GAL_GRADE= python3 test_knz326.py > $LOG/test_knz.log 2>&1 ) \
  && V[regress]=PASS || { V[regress]=FAIL; say "regression FAILED (see $LOG/test_*.log) -- continuing, but do not trust the result"; }

# 1) seed ---------------------------------------------------------------------------------------------------------------
if [ -z "${SEED:-}" ]; then
  SEED=$(ls -t $W/*G${GRADE/,/*}*.npz $W/*grade*.npz 2>/dev/null | grep -v final | head -1)
  [ -z "$SEED" ] && SEED=${FALLBACK:-$W/R300_orbit_23_14_128_8_exact.npz}
  [ -f "$SEED" ] || SEED=$W/R300_orbit_23_14_128_8.npz
fi
if [ ! -f "$SEED" ]; then
  say "no seed on disk: running orbit300.sh (geometric DNS + Newton, many hours) and prolonging"
  GAL_ZONE= GAL_GRADE= GAL_DTN_K0= GAL_DTN_KNZ= bash orbit300.sh > $LOG/orbit300.log 2>&1; SEED=$W/R300_orbit_23_14_128_8.npz
  [ -f "$SEED" ] || { say "FAIL: no seed"; exit 1; }
fi
say "1) seed $SEED  ($(py "import numpy as np,json;z=np.load('$SEED',allow_pickle=True);m=json.loads(str(z['meta'])) if 'meta' in z.files else {};print('size',m.get('size_spec',m.get('size',{}).get('spec') if isinstance(m.get('size'),dict) else m.get('size')),'res',m.get('res'),'Om',float(z['x'][-1]))" 2>&1))"
# gal_newton prolongs layout (geometric -> graded) via prolong_gal; it does not check the seed's DtN convention (only the
# resume path checks GAL_GRADE), so the seed is passed as is.
SEEDX=$SEED
python3 -c "import numpy as np; np.load('$SEED')['x']" || { say "FAIL: cannot read seed"; exit 1; }

# 2) DtN tables -----------------------------------------------------------------------------------------------------------
K0T=dtnK0arb_v1_M${M}_R300.0_Re65.0.npz
if [ ! -f $CACHE/$K0T ]; then
  if [ -f ../a313/$K0T ]; then cp ../a313/$K0T $CACHE/; say "2) k=0 table copied from a313"
  else say "2) building k=0 arb table (M=$M)"; python3 ../a313/dtnk0_313.py build $M 300 65 --procs $PROCS > $LOG/dtnk0.log 2>&1 \
       || { say "FAIL: k=0 table build"; exit 1; }; [ -f $CACHE/$K0T ] || cp $(ls -t ../a313/dtnK0arb*M${M}_R300*.npz $CACHE/dtnK0arb*M${M}_R300*.npz 2>/dev/null | grep -v oob | head -1) $CACHE/$K0T 2>/dev/null
  fi
fi
# anchor: reuse an existing complete k=1..8 set within 1e-5 of the seed's Omega, else build at the seed's Omega
build_knz() {  # $1 = Omega hex
  for k in $(seq 1 $K); do
    f=$CACHE/dtnKarb_v1_M${M}_R300.0_Re65.0_k${k}_Om$1.npz
    [ -f $f ] && continue
    say "   building k=$k table at Om*=$1"
    python3 ../a326/dtnk_326.py build $M 300 $k $1 65 --deriv --procs=$PROCS --out=$f > $LOG/dtnk_k${k}_$1.log 2>&1 \
      || { say "FAIL: k=$k table build (see $LOG/dtnk_k${k}_$1.log)"; exit 1; }
  done; }
pick_anchor() {  # $1 = Omega float -> echo hex of a complete existing set within 1e-5, or of $1
  py "
import glob,re,os
om=float('$1'); best=None
for f in glob.glob('$CACHE/dtnKarb_v1_M${M}_R300.0_Re65.0_k1_Om*.npz'):
    h=re.search(r'_Om(.*)\.npz',f).group(1); o=float.fromhex(h)
    if all(os.path.exists(f.replace('_k1_','_k%d_'%k)) for k in range(1,$K+1)) and abs(o-om)<=1e-5 and (best is None or abs(o-om)<abs(best[0]-om)): best=(o,h)
print(best[1] if best else om.hex())"; }
OM0=$(py "import numpy as np;print(repr(float(np.load('$SEEDX')['x'][-1])))")
OS=$(pick_anchor $OM0); say "2) Om(seed)=$OM0  anchor Om*=$OS ($(py "print(float.fromhex('$OS'))"))"
build_knz $OS

# 3) Newton --------------------------------------------------------------------------------------------------------------
TIMEV=; [ -x /usr/bin/time ] && TIMEV="/usr/bin/time -v"   # B4: optional (absent on some hosts)
newton() {  # $1 seed  $2 out  $3 log
  GAL_ZONE=$ZONE GAL_DTN_KNZ_OMEGA=$OS $TIMEV python3 -u gal_newton.py --seed $1 --size $SIZE --out $2 --tol $TOL --maxit 15 \
     --memcap $MEMCAP ${NEWTON_ARGS:-} > $3 2>&1; RC=$?
  grep -E "^\[Re=65 it" $3 | cut -c1-150 | tail -8
  say "   exit $RC  maxRSS $(grep 'Maximum resident' $3 | awk '{printf "%.1f GB", $NF/1048576}')  wall $(grep 'Elapsed (wall' $3 | awk '{print $NF}')"
  return $RC; }
say "3) Newton $SIZE G$GRADE  tol $TOL  -> $OUT"
newton $SEEDX $OUT $LOG/newton1.log; RC=$?
# 4) re-anchor if the converged Omega left the Taylor-validity window of the k!=0 tables (326 S2: |Om - Om*| <= 1e-5)
if [ $RC -eq 0 ]; then
  OMF=$(py "import numpy as np;print(repr(float(np.load('$OUT')['x'][-1])))")
  DOM=$(py "print(abs($OMF-float.fromhex('$OS')))")
  if py "import sys;sys.exit(0 if $DOM>1e-5 else 1)"; then
    say "4) |Om-Om*| = $DOM > 1e-5: rebuilding k!=0 tables at $OMF and re-polishing"
    OS=$(pick_anchor $OMF); build_knz $OS     # Fix B: reuse a cached complete set within 1e-5 of the converged Omega
    mv $OUT $LOG/newton1_out.npz; newton $LOG/newton1_out.npz $OUT $LOG/newton2.log; RC=$?
  else say "4) |Om-Om*| = $DOM <= 1e-5: anchor valid"; fi
fi
export GAL_DTN_KNZ_OMEGA=$OS
if [ $RC -ne 0 ]; then V[newton]="FAIL(exit $RC)"; say "NEWTON NOT CONVERGED (exit $RC); tail:"; tail -5 $LOG/newton*.log | tail -6
else
  RES=$(py "import numpy as np,json;print(json.loads(str(np.load('$OUT',allow_pickle=True)['meta'])).get('res'))")
  py "import sys;sys.exit(0 if float('$RES')<=$TOL*1.0001 else 1)" && V[newton]="PASS(|R|=$RES)" || V[newton]="FAIL(|R|=$RES)"
fi

if [ -f $OUT ]; then
# zone of the CHECKPOINT (Fix B): every post-Newton step uses the orbit's own size + GAL_ZONE, never the shell's guess
OSIZE=$(py "import json,numpy as np,sys;sys.path.insert(0,'.');import gal_core as gc;m=json.loads(str(np.load('$OUT',allow_pickle=True)['meta']));print(gc.size_str(m.get('size_spec') or m.get('size')))")
OZONE=$(py "import json,numpy as np,sys;sys.path.insert(0,'.');import gal_core as gc;print(gc.zone_env('$OSIZE'))"); [ "$OZONE" = 0 ] && OZONE=
say "   checkpoint size $OSIZE  zone ${OZONE:-off}"
if [ -n "$ZONE" ] && [ -z "$OZONE" ]; then say "FAIL: ZONE=$ZONE requested but the checkpoint is single-zone"; V[newton]="FAIL(zone lost)"; fi
# 5) def350 per element + 351 regional targets ---------------------------------------------------------------------------
say "5) def350 (per element)"
OOB=$(ls ../a313/dtnK0arb_v1_M${M}_R300.0_Re65.0_oob313.npz 2>/dev/null | head -1)
( cd ../a350 && GAL_ZONE=$OZONE OMP_NUM_THREADS=$D350_THREADS python3 def350.py $OUT ${OOB:+--oob=$OOB} --edge --json=$LOG/def350.json > $LOG/def350.log 2>&1 ) \
  || say "def350 exited nonzero (see $LOG/def350.log)"
if [ -f $LOG/def350.json ]; then
  py "
import json,math
d=json.load(open('$LOG/def350.json')); pe=d['per_element']; NE=d.get('N_E') or 0.0; NE=0.0 if NE!=NE else NE
T=[tuple(map(float,t.split(','))) for t in '$TARGETS'.split(';')]
ok=True; print('   region        elems  B_sm(rss)   B_nd(sum)  total      target     ratio  verdict   worst elem (rate/deg, last/max)')
for i,(a,b,t) in enumerate(T):
    E=[e for e in pe if a<=0.5*(e['ra']+e['rb'])<b]
    if not E: continue
    bs=math.sqrt(sum(e['B_sm']**2 for e in E)); bn=sum(e['B_nd_right'] for e in E); tot=bs+bn+(NE if i==len(T)-1 else 0)
    w=max(E,key=lambda e:e['B_sm']); v=tot<=t; ok&=v
    print(f'   [{a:5.0f},{b:5.0f}]  {len(E):3d}   {bs:.3e}  {bn:.3e}  {tot:.3e}  {t:.2e}  {tot/t:7.2g}  {\"PASS\" if v else \"FAIL\"}   e{w[\"e\"]} [{w[\"ra\"]:.0f},{w[\"rb\"]:.0f}] {w[\"B_sm\"]:.1e} ({w[\"rate\"]:.2f}, {w[\"lastmax\"]:.0e})')
print('   (E) band edge N_E=%.2e charged to the outer region'%NE)
# diagnosis for the contingency (FINAL300_PLAN sec.3): radial vs angular limited, per failing element
for e in pe:
    ang=e.get('B_edge', e.get('m_shell',[0]*10)[-1]); tot=e['B_sm']   # Fix B: per-element M_e<|m|<=2M_e (zone-correct)
    lim='ANGULAR(|m|>M)' if ang>0.5*tot else ('RADIAL(p/h)' if e['lastmax']>1e-6 else 'mixed')
    if tot>1e-6: print(f'   diag e{e[\"e\"]:2d} [{e[\"ra\"]:6.1f},{e[\"rb\"]:6.1f}] M_e {e.get(\"M_e\",\"-\")} B_sm {tot:.1e} |m|>M_e share {ang/max(tot,1e-300):.2f} rate {e[\"rate\"]:.2f} last/max {e[\"lastmax\"]:.0e} -> {lim}')
open('$LOG/regions.ok','w').write('PASS' if ok else 'FAIL')
" | tee $LOG/regions.txt
  V[def350]=$(cat $LOG/regions.ok 2>/dev/null || echo FAIL)
  if [ -n "$OZONE" ] && ! grep -q "^(zone) r_d=" $LOG/def350.log; then V[def350]="FAIL(zone lines missing)"; fi
  if [ "$DRY" = 1 ] && [[ "${V[def350]}" == FAIL ]]; then V[def350]="PASS(dry: ran; regional targets not applicable at tiny size)"; fi
else V[def350]="FAIL(no json)"; fi

# 6) resid340 boundary-layer check over the last NEL elements ------------------------------------------------------------
say "6) resid340 (last $NEL elements)"
( cd ../a339 && GAL_ZONE=$OZONE R340_NEL=$NEL timeout 3600 python3 resid340.py $OUT 200 > $LOG/resid340.log 2>&1 )
grep -E "BOUNDARY-LAYER|recommended|smooth fit" $LOG/resid340.log | sed 's/^/   /'
grep -q "BOUNDARY-LAYER ARTEFACT in the last strip: no" $LOG/resid340.log && V[resid340]=PASS || V[resid340]=FAIL
grep -q "smooth fit.*nan" $LOG/resid340.log && V[resid340]="FAIL(nan smooth fit: window too short, raise NEL)"   # Fix B
if [ -n "$OZONE" ] && ! grep -q "^zone: per-element M_e" $LOG/resid340.log; then V[resid340]="FAIL(zone not seen by trace232)"; fi
if [ "$DRY" = 1 ] && [[ "${V[resid340]}" == FAIL ]] && grep -q "BOUNDARY-LAYER ARTEFACT in the last strip: YES" $LOG/resid340.log; then
  V[resid340]="PASS(dry: ran zone-aware; boundary-layer verdict YES is physics at tiny M)"; fi

# 7) jcheck --------------------------------------------------------------------------------------------------------------
if [ "$JCHECK" = 1 ]; then
  say "7) jcheck (<= ${JC_HOURS} h)"
  GAL_ZONE=$OZONE GAL_DTN_KNZ_OMEGA=$OS timeout $((JC_HOURS*3600)) python3 jcheck.py $OUT $OSIZE > $LOG/jcheck.log 2>&1
  V[jcheck]=$(py "
import re
L=[l for l in open('$LOG/jcheck.log') if 'rel err' in l]
if not L: print('FAIL(no output)')
else:
    w=max(min(float(x) for x in re.findall(r'1e-[468] ([0-9.e+-]+)',l)) for l in L)
    print(('PASS' if w<=1e-8 else 'FAIL')+'(worst best-h rel err %.1e over %d dirs)'%(w,len(L)))")
else V[jcheck]=SKIPPED; fi

# 8) spec #8 band-edge gain (final test) -----------------------------------------------------------------------------------
ZONE8=${ZONE8:-proxy}
if [ -n "$OZONE" ] && [ "$ZONE8" != 0 ] && [ -f $LOG/def350.json ]; then
  MIN=$(py "print('$OZONE'.split(',')[1])"); TAGC=${GRADE/,/_}_${E}_${P}_${MIN}_${K}
  python3 ../a350/zone8_proxy.py $OUT $LOG/zone8_trunc.npz > $LOG/zone8.txt 2>&1
  if [ "$ZONE8" = full ] && [ "$DRY" != 1 ] && [ "${ZONE8_FORCE:-0}" != 1 ]; then
    say "8) ZONE8=full refused at production size: the single-zone M_in reference needs an f64 PC (single-zone f32 diverges at k=0,"
    say "   same defect the zone path fixes with GAL_PC_K0_F64) = ~79 GB PC at M_in=192; using ZONE8=proxy (ZONE8_FORCE=1 overrides)"
    ZONE8=proxy
  fi
  if [ "$ZONE8" = full ]; then
    say "8) spec #8 (full): single-zone M_in=$MIN reference via child final300.sh (log $LOG/zone8_child.out)"
    ZC=${ZONE8_CAP:-66}; [ "$DRY" = 1 ] && ZC=$MEMCAP
    env -u GAL_ZONE M=$MIN ZONE=0 ZONE8=0 JCHECK=0 PCP=1 PC_CAP=$ZC MEMCAP=$ZC SEED=$LOG/zone8_trunc.npz W=$W \
        DRY=$DRY GRADE=$GRADE E=$E P=$P K=$K TOL=$TOL NEWTON_ARGS="--gmres-restart 40 --defl-k 2" GAL_PC_DTYPE=${ZONE8_DTYPE:-f64} \
        bash $G/final300.sh > $LOG/zone8_child.out 2>&1
    CJ=$W/final300_G$TAGC/def350.json
  else
    say "8) spec #8 (proxy): def350 of the zone orbit truncated to single-zone M_in=$MIN (reported, not gated)"
    ( cd ../a350 && env -u GAL_ZONE OMP_NUM_THREADS=$D350_THREADS python3 def350.py $LOG/zone8_trunc.npz ${OOB:+--oob=$OOB} --edge \
        --json=$LOG/zone8_trunc.json > $LOG/zone8_trunc.log 2>&1 ); CJ=$LOG/zone8_trunc.json
  fi
  if [ -f "$CJ" ]; then
    python3 ../a350/zone8_def350.py $LOG/def350.json $CJ $LOG/def350.json --res=0.05 >> $LOG/zone8.txt 2>&1; ZRC=$?
    sed 's/^/   /' $LOG/zone8.txt | tail -14
    B=$(grep -o '^(B).*' $LOG/zone8.txt | cut -c1-100)
    if [ "$ZONE8" = full ]; then [ $ZRC = 0 ] && V[zone8]="PASS(full: $B)" || V[zone8]="FAIL(full: $B; see $LOG/zone8.txt)"
    else V[zone8]="INFO(proxy, lower bound, not gated: $B)"; fi
  else V[zone8]="FAIL(no S_Min def350 json; see $LOG/zone8*.out/log)"; fi
fi
fi

# summary ---------------------------------------------------------------------------------------------------------------
echo; echo "==================== FINAL300 SUMMARY  ($SIZE, GAL_GRADE=$GRADE, ZONE=${ZONE:-off}, DRY=$DRY, Om*=$OS) ===================="
for k in regress newton def350 resid340 jcheck zone8; do printf "  %-9s %s\n" $k "${V[$k]:-not run}"; done
ALL=PASS; for k in regress newton def350 resid340; do [[ "${V[$k]:-x}" == PASS* ]] || ALL=FAIL; done
[[ "${V[jcheck]:-SKIPPED}" == FAIL* ]] && ALL=FAIL
[[ "${V[zone8]:-SKIPPED}" == FAIL* ]] && ALL=FAIL
echo "  OVERALL   $ALL     orbit: $OUT     logs: $LOG/"
echo "  env for downstream (b8/na326/loc351): GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_GRADE=$GRADE GAL_DTN_K0=arb GAL_DTN_KNZ=arb GAL_DTN_KNZ_OMEGA=$OS"
[ $ALL = PASS ]
