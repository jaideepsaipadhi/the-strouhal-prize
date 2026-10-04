#!/bin/bash
# doc 210 POD sweep: frozen Stokes ring-coupling pieces on a log k-grid (ratio 1.01) from 120 to 5e5.
# Per k: y_S (core data), N1c (core, allHm1), N1e (exterior R=1000, S2=[20,24], allHm1); modes 0Z,0F,1,2,3,6,12.
# hx = min(1e-3, delta/6), delta = sqrt(nu/(Om k)).  Output: pod210_out/*.txt ; then: python3 bound210.py (update arrays) or grep.
# run:  cd /root/cyl/prod/final_proof/scripts && OMP_NUM_THREADS=1 bash pod210.sh 120   (arg = parallel jobs)
P=${1:-120}; mkdir -p pod210_out
python3 - <<'PY' > pod210_jobs.txt
import numpy as np
nu=2/65; Om=0.4365431628
k=120.0
while k<=5e5:
    d=np.sqrt(nu/(Om*k)); hx=min(1e-3,d/6)
    for tag,env in (("yS","DATA=core"),("N1c","DATA=allHm1"),("N1e","DATA=allHm1 R=1000 RCP=20 RC=24")):
        print(f"{tag} {k:.3f} {hx:.3e} {env}")
    k*=1.01
PY
awk '$2<30000' pod210_jobs.txt | xargs -P $P -L 1 bash -c 'tag=$0; k=$1; hx=$2; shift 2; env "$@" python3 frozen210.py $hx 0Z,0F,1,2,3,6,12 $k > pod210_out/${tag}_${k}.txt 2>&1'
awk '$2>=30000' pod210_jobs.txt | xargs -P 4 -L 1 bash -c 'tag=$0; k=$1; hx=$2; shift 2; env "$@" python3 frozen210.py $hx 0Z,0F,1,2,3,6,12 $k > pod210_out/${tag}_${k}.txt 2>&1'   # big grids: ~6-12 GB each
echo DONE; ls pod210_out | wc -l
