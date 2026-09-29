# SIDE_RUNBOOK (v28) — side jobs next to the Galerkin run
What runs (in order, each stamped only on success): A p29 bad-chunk rerun+merge (/workspace/p29) · B pod_bench (16 threads) · C0 certified defect of bundled pol_k16 · C certified defect of /workspace/gal_run/s2_k16.npz.
Safety: whole side group capped at SIDE_GB=8 GB RSS (watchdog, own session, kills by process group); per-process `ulimit -v` 16 GB; nice 10, no CPU pinning; pauses (SIGSTOP) while any `gal_dns.py --size doc80` runs.
Why 8 GB: gal_newton's memory guard reads CGROUP-WIDE usage (trips at 0.9×55 = 49.5 GB). M=270 Newton at K=16 ≈ 37 GB + side 8 GB stays under it.

## Install + launch (from /workspace, bundle uploaded there)
    cd /workspace && sha256sum side_bundle.tar.gz | cut -c1-16 && tar xzf side_bundle.tar.gz && cd side && nohup bash side_run.sh >/dev/null 2>&1 &
## Monitor
    tail -n 5 /workspace/side/logs/side_latest.log; ls /workspace/side/stamps; cat /workspace/side/watchdog.state
## Stop
    kill -TERM -- -$(cat /workspace/side/side.pgid)
## Rerun = same launch command (stamped stages are skipped). Skip stages: SKIP_STAGES=A,B
## Paste back
    grep -hE 'A:|B:|C0:|C:|ABORT|watchdog' /workspace/side/logs/side_latest.log | tail -20; tail -3 /workspace/p29/p29_logs_v27/MERGE.txt
