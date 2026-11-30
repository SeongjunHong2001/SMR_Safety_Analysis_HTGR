import copy

from judge import hot
from minilite.sim import Simulation, accident, steady

base = Simulation("sfr30.inp")
steady(base)
print("사고   g     고온 출구 최고  피복 안쪽 최고")
for name in ("ulof", "utop"):
    for g in (1.25, 1.0):                    # 오리피스 있음 · 없음
        sim = copy.deepcopy(base)
        accident(sim, name)
        r = sim.run(600.0, 0.1, lambda s: hot(s, g=g))
        print(f"{name:5s} {g:4.2f}  {r[:, 0].max():12.1f}"
              f"  {r[:, 1].max():12.1f}")
