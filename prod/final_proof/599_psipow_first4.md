# 599 — ‖Ψ^k x‖ on the weakest direction: 0.965, 1.027, 0.984, 0.928 (k=1..4). There's no falloff by N≈4, so the simple residence picture of 598 is too optimistic.

x is the G-weakest direction of I−Ψ from the k=16 Krylov space (phase projected each step). Its structure:
- 82% of its 10<r<44 energy lies within ±30° of the wake axis;
- the net-circulation (potential-vortex) share is 0.9%, so it is **not** the second neutral direction of 592;
- the m=0 energy share is 8%.

Norm ratios ‖Ψ^k x‖/‖x‖ in the G norm: 0.965, 1.027, 0.984, 0.928.

## Reading
- (I−Ψ)x is small (σ = 0.28) while ‖Ψx‖ ≈ ‖x‖: Ψ **moves** x without shrinking it, which is the shift behaviour of 598.
- The norm should drop once the packet has left the disc. It holds for 4 periods instead, so convective gain in the near wake (g > 1 per period) roughly cancels the outflow. In the toy model that is N≈4 with g≈1.3–1.6.
- Lemma 598 with N=4 and ε≈0.93 would give only b ≲ 4/0.07 ≈ 60, which is useless. Everything depends on how fast ‖Ψ^k x‖ falls for k=5–7, once the amplified packet passes r=48.

## Running
psipow.py is running to k=7 and saving iterates (/tmp/psipow_Y.npy).
- If ‖Ψ^6‖ ≈ 0.5, the lemma gives b ≲ 12.
- If it stays near 1, there is a slow wake direction with nearly unit gain over many periods. The splitting then has to change: a smaller disc, with the wake moved into the analytically treated conveyor.
