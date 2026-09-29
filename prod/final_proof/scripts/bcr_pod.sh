#!/bin/bash
# doc 136 pod side job (<=32 cores, <=15 GB): bordered low-k core on the real orbit, resolution ladder.
# Each line is independent; peak RSS modelled in 136 sec.4 (Mp<=24: <~8 GB; Mp=48 does not fit, see 136 sec.4).
cd "$(dirname "$0")"
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
for K in 8 16; do
  BCR_VERIFY=1 python3 -u bcr_core.py $K 4 2 4   > bcr_core_k${K}_m4.log  2>&1
  for Mp in 8 16 24; do python3 -u bcr_core.py $K $Mp 2 5 > bcr_core_k${K}_m${Mp}.log 2>&1; done
  # Mp=48 (full) NOT in 15 GB: block_sec dict alone 5 GB + 15 complex blocks ~6 GB; needs a streamed assembly
done
grep -h RESULT bcr_core_k*_m*.log > bcr_results.jsonl
