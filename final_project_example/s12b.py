from minilite.sim import Simulation, accident, steady

sim = Simulation("sfr30.inp")
steady(sim)
accident(sim, "ulof")
sim.run(1800.0, 0.1)                          # 30분 뒤
k = sim.kin
d = sim.temps() - k.ref                       # 기준에서 오른 온도
parts = k.alpha * d                           # 경로별 반응도 (pcm)
print(f"30분 뒤 출력 {sim.power / k.q0:.3f}, 유량비 "
      f"{sim.loop.m / 152:.3f}")
for nm, dd, rr in zip(("연료", "냉각재", "입구"), d, parts):
    print(f"  {nm:4s} ΔT {dd:+7.2f} K  반응도 {rr:+7.2f} pcm")
print(f"  합 {parts.sum():+.2f} pcm (β = 330 pcm)")
print(f"  핵분열 출력 n = {k.n:.3f}")
