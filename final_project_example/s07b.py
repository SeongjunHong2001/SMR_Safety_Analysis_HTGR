from minilite.sim import Simulation, steady

sim = Simulation("sfr30.inp")
steady(sim)
sim.kin_on = False
sim.power = 0.6e6                  # 붕괴열 수준(2 %)으로 고정
sim.trip = 0.0                         # t = 0 에 펌프 정지
print("  t(s)   유량/정격   펌프만 1/(1+t/τ)")
for t in (0, 5, 10, 20, 40, 60, 120, 300, 600):
    sim.run(t, 0.1)
    pump = 1 / (1 + t / 10)            # 펌프만 있을 때
    print(f"{t:6.0f}   {sim.loop.m / 152:8.3f}   {pump:8.3f}")
