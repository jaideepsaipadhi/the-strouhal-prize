# residual of the new orbit.   r9.sh KSET nxi hs      env WK OTH KXO PDT NQT mesh STRONG
. /tmp/w909/envS.sh; export PYTHONWARNINGS=ignore PD=${PDT:-5} NQ=${NQT:-8} OMP_NUM_THREADS=${NTH:-2} OPENBLAS_NUM_THREADS=${NTH:-2} WAKE=$WK R0=1 FIXK=0 KENDS=""; unset START PROJ FROM; export KB=1
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908; python3 res9.py $1 $2 $3 2>&1
