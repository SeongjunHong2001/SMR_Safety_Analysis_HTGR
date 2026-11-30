import numpy as np

from minilite.sim import Simulation, probe, steady

sim = Simulation("sfr30.inp")
steady(sim)                              # 정상 상태 + 동특성 켬
r = sim.run(600.0, 0.1, probe)           # 사고 없이 600 s
names = ["P/P0", "유량비", "입구", "평균 출구", "고온 출구",
         "연료 최고"]
print("값          처음       끝      최대 변화")
for k, nm in enumerate(names, 1):
    d = np.max(np.abs(r[:, k] - r[0, k]))
    print(f"{nm:6s} {r[0, k]:10.4f} {r[-1, k]:10.4f}  {d:.1e}")
