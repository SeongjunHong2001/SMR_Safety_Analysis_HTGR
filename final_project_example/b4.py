import copy

from minilite.sim import Simulation, accident, probe, steady

base = Simulation("sfr30.inp")
steady(base)                                  # 정상 상태 한 번
print("  Δt (s)  걸음 수  평균 출구 최고  고온 출구 최고")
for dt in (1.0, 0.5, 0.2, 0.1, 0.05):
    sim = copy.deepcopy(base)                 # 같은 출발점
    accident(sim, "ulof")
    r = sim.run(300.0, dt, probe)
    print(f"{dt:8.2f} {len(r) - 1:8d} {r[:, 4].max():14.2f}"
          f" {r[:, 5].max():14.2f}")
