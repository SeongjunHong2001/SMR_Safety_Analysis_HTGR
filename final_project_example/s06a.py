from minilite.loop import CP
from minilite.sim import Simulation, steady

sim = Simulation("sfr30.inp")
steady(sim)                            # 출력 고정 4000 s
lp, c = sim.loop, sim.fuel.cells
print("칸       T(°C)   받은 열 Q(MW)")
for i in c:
    print(f"{lp.names[i]:7s} {lp.T[i]:7.2f}  {lp.Q[i] / 1e6:7.3f}")
rise = lp.T[c[-1]] - lp.T[c[0] - 1]
print(f"유량 {lp.m:.2f} kg/s, 노심 온도 상승 {rise:.2f} K")
print(f"Q/(m cp) = {lp.Q[c].sum() / (lp.m * CP):.2f} K")
