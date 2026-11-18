# 400 — Pre-compute cleanup: 393.1 superseded, 272 stage by monotonicity, sandbox limits

Status: 2026-11-18.

1. **393.1 (weighted velocity tail T′_s) is SUPERSEDED, so drop it.** Pricing it now shows it is costly: the weighted pressure term includes the wall-pressure
   part, which scales like kΩ (ν‖∇q‖ ≤ 0.74‖g‖, 396), with g ~ kΩu. In threshold units this costs s·c·kΩ with c ≈ 1.5, i.e. it effectively replaces Ω by
   (1 − sc)Ω ≈ 0.26Ω at s = ½ (and the weighted Riesz constant at s = ½ is 1.6963, the 188 Mellin value at α = 1 − s, by duality). Nothing needs 393.1 any more:
   the exterior decay goes through **395.1 (vorticity form, polynomial weight, no pressure)** plus the multipole 393.2. 393.4 only uses those. Item list updated.
2. **The 272 stage at ν = 0.04.** Its scripts are not in the repo. The 205 and 219 stages both decrease at Re 50 (×0.84, ×0.885), and every group-A constant is
   monotone increasing in A = D/√(4πν), which decreases with ν. The 272 summands (+23 in Z2) are of the same type, so the **Re 65 value is a conservative
   bound for Re 50** (IND; a formal rerun needs the scripts rebuilt).
3. **Remaining x̄-free work:** an arb C_S (396; float ≈ 1.3); 395.1's abstract constants (C_BS,p). Everything else needs the Re = 50 orbit.
4. **Compute environment.** This sandbox has 2 CPUs and is not suitable for the orbit (doc 66/69: R300 orbits ran at ~30 GB, 85 min per Newton step on the pod).
   The orbit, enclosures, buffer and coupled certification must run on a pod or the 256-core machine.
