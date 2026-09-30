# Pod commands pending (held 2026-09-29; user away from laptop)

1. M=270 progress:
   cd /workspace/gal_run270 && ls stamps/ && tail -3 logs/s2_k8.log && tail -3 run_gal.log

2. Side stage C relaunch (bundle v29, sha256 prefix 90f0c6d8ad19890b; upload side_bundle.tar.gz to /workspace first):
   cd /workspace && sha256sum side_bundle.tar.gz | cut -c1-16    # expect 90f0c6d8ad19890b
   mv side side_v28_old && tar -xzf side_bundle.tar.gz
   cd side && SKIP_STAGES=A,B,C0 SIDE_GB=12 nohup bash side_run.sh > /dev/null 2>&1 &
   sleep 60; tail -5 logs/side_latest.log

## 185 — decisive residual measurement (no PC, ~3 GB, minutes)
Copy scripts/strongres3.py into the pod's scripts dir (next to gal/), then for each stage-2 orbit checkpoint:
  ls /workspace/gal_run270/*/ | grep -i npz        # find the M=160 and M=270 checkpoints (e.g. s2_k8.npz)
  cd <scripts dir>
  NS=1000 python3 strongres3.py <M160 ckpt> 16,14,160,8
  NS=1000 python3 strongres3.py <M270 ckpt> 16,14,270,8
  for Mt in 120 160 200 240; do NS=1000 python3 strongres3.py <M270 ckpt> 16,14,270,8 8 $Mt; done
Report the ‖P F‖ lines. If total ‖PF‖ at M=270 is ≲1e-4 and falling fast with Mt, the angular route is viable; if ≈1e-1…1e-2, it is not.
## 186 — use strongres3.py v2 (prints UPPER and LOWER lines; values already ÷√2π). Same commands as 185; paste both lines per run.
